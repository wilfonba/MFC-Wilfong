!>
!! @file
!! @brief Contains module m_projection

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief All-Mach pressure projection, Fuster and Popinet JCP (2018): advection by a persistent face velocity, then the face-based
!! pressure equation p - rho*c^2*tau^2*div(rho_f^-1 grad p) = p_adv - rho*c^2*tau*div(u*_f), solved by m_multigrid
module m_projection

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_variables_conversion
    use m_boundary_common
    use m_eos
    use m_body_forces
    use m_riemann_state
    use m_projection_helpers
    use m_multigrid
    use m_multigrid_amr
    use m_ibm, only: ib_markers, ib_vblow, ib_blowing
    use m_thermochem, only: num_species, molecular_weights, gas_constant, get_mixture_molecular_weight, &
        & get_mixture_specific_heat_cv_mass, get_mixture_energy_mass, get_species_enthalpies_rt
    use m_chemistry, only: compute_viscosity_and_inversion
    use m_nvtx
    use m_constants

    implicit none

    private; public :: s_initialize_projection_module, s_projection_rhs, s_projection_face_props, s_projection_heat, &
        & s_projection_rates, s_projection_apply, s_projection_frame, s_projection_regrid_begin, s_projection_regrid_end, &
        & s_finalize_projection_module, proj_phase_system, proj_phase_correct

    !> Phases of an AMR block's stage (s_projection_apply): its star faces and pressure system, before the base grid's composite
    !! solve, and its correction, after
    integer, parameter :: proj_phase_system = 1, proj_phase_correct = 2

    real(wp), allocatable, dimension(:,:,:,:) :: u_face             !< face velocity; index j is the face between cells j and j+1
    real(wp), allocatable, dimension(:,:,:,:) :: u0_face            !< the face velocity that transported the current stage
    real(wp), allocatable, dimension(:,:,:)   :: divu_face, p_rate  !< div of u_face, and the pressure transport rate
    !> upwind pressure flux on the faces of one direction, then their acceleration in the correction
    real(wp), allocatable, dimension(:,:,:) :: face_flux
    real(wp), allocatable, dimension(:,:,:) :: p_stage, p_step0
    real(wp), allocatable, dimension(:,:,:) :: rhostar            !< star density with one ghost layer
    real(wp), allocatable, dimension(:,:,:) :: p_diag, p_sys_rhs  !< SPD system: D_c and right-hand side
    real(wp), allocatable, dimension(:,:,:) :: p_guess            !< pressure-solve initial guess, then solution
    !> Face conductances A_f/(rho_f d_f) of the pressure operator, x, y and z faces; indexed as u_face
    real(wp), allocatable, dimension(:,:,:)          :: cond_x, cond_y, cond_z
    real(stp), allocatable, dimension(:,:,:), target :: p_solved  !< solved pressure, with ghosts for the halo
    type(scalar_field), dimension(1)                 :: p_solved_sf
    $:GPU_DECLARE(create='[p_solved_sf]')
    $:GPU_DECLARE(create='[u_face, u0_face, divu_face, p_rate, face_flux, p_stage, p_step0, rhostar, p_diag, p_sys_rhs, p_guess]')
    $:GPU_DECLARE(create='[cond_x, cond_y, cond_z, p_solved]')
    !> 1 in stationary immersed-boundary cells, with ghosts: faces touching them are closed, which decouples the body from the
    !! pressure solve and keeps flow out of it, while the ghost-cell method sets the body's boundary conditions at its surface
    real(stp), allocatable, dimension(:,:,:), target :: solid
    type(scalar_field), dimension(1)                 :: solid_sf
    $:GPU_DECLARE(create='[solid, solid_sf]')
    !> Well-balanced surface tension, set over one ghost layer: curvature (1) and |grad c| (2), both zero outside the interface band
    real(wp), allocatable, dimension(:,:,:,:) :: curv
    !> grad(alpha_1) (1:num_dims) and its magnitude (0), set over two ghost layers
    real(wp), allocatable, dimension(:,:,:,:) :: grad_alpha
    $:GPU_DECLARE(create='[curv, grad_alpha]')

    !> Boundary code of each domain face, low (1) and high (2) side, copied from bc_type: walls and boundary patches per face
    integer, allocatable, dimension(:,:,:) :: bc_face_x, bc_face_y, bc_face_z
    $:GPU_DECLARE(create='[bc_face_x, bc_face_y, bc_face_z]')
    !> Extrapolation (-3) faces with bc_[x,y,z]%pres_out set are pressure outlets: the solve couples them to a ghost at pres_out
    logical, dimension(3)  :: has_pres_out
    real(wp), dimension(3) :: pres_out
    logical, dimension(3)  :: seam_lo, seam_hi  !< that side couples to another rank or, periodically, to this one
    $:GPU_DECLARE(create='[has_pres_out, pres_out, seam_lo, seam_hi]')
    logical :: faces_ready       !< u_face has been seeded from the cell velocities
    logical :: well_balanced_st  !< well-balanced surface tension
    $:GPU_DECLARE(create='[well_balanced_st]')
    !> Loop bounds by direction d: face_bounds(:, d) spans the d faces (-1 to m, n, p along d); plane_bounds(:, d, plane_*) one
    !! plane normal to d (m_constants)
    type(int_bounds_info), dimension(3, 3)                               :: face_bounds
    type(int_bounds_info), dimension(3, 3,plane_ghost_lo:plane_ghost_hi) :: plane_bounds
    !> The cells and g ghost layers (g = 1, 2) in each active direction: ghost_bounds(:, g)
    type(int_bounds_info), dimension(3, 2) :: ghost_bounds
    $:GPU_DECLARE(create='[face_bounds, plane_bounds, ghost_bounds]')

    !> AMR frames (s_projection_frame), each sized as its grid: the face velocities (u_face in 1:num_dims, u0_face after) and the
    !! stage pressure (1), step-start pressure (2) and pressure rate (3) of the base grid (frame 0) and of each block; whether a
    !! frame's faces are seeded. regrid_u holds the new blocks' face velocities while a regrid replaces the frames
    integer                                        :: cur_frame = 0
    type(mg_amr_grid), dimension(0:mga_max_blocks) :: frame_u, frame_p
    type(mg_amr_grid), dimension(0:mga_max_blocks) :: regrid_u
    logical, dimension(0:mga_max_blocks)           :: frame_ready = .false.
    !> The blocks a regrid replaces: their count and each one's origin
    !! (its first cell's index among all cells of its level), its last cell index and its level
    integer                               :: old_blocks = 0
    integer, dimension(3, mga_max_blocks) :: old_org = 0, old_last = 0
    integer, dimension(mga_max_blocks)    :: old_lev = 0
    logical                                     :: block_frame = .false.  !< the working frame is an AMR block
    !> The working frame's grid in the composite solve and its parent's; its parent's cell under its first cell; its ratio
    integer               :: frame_id = 0, frame_par = 0, frame_lo(3) = 0, frame_ratio = 1
    logical, dimension(3) :: seam_lo_base, seam_hi_base, has_pres_out_base
    $:GPU_DECLARE(create='[frame_u, frame_p, regrid_u, block_frame, frame_id, frame_par, frame_lo, frame_ratio]')

contains

    !> Allocates the projection's face and pressure arrays and sets its boundary data and loop bounds
    impure subroutine s_initialize_projection_module()

        integer :: i

        @:ALLOCATE(u_face(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                   & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end, 1:num_dims))
        @:ALLOCATE(u0_face(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                   & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end, 1:num_dims))
        @:ALLOCATE(divu_face(0:m_alloc, 0:n_alloc, 0:p_alloc), p_rate(0:m_alloc, 0:n_alloc, 0:p_alloc))
        @:ALLOCATE(p_stage(0:m_alloc, 0:n_alloc, 0:p_alloc), p_step0(0:m_alloc, 0:n_alloc, 0:p_alloc))
        @:ALLOCATE(face_flux(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                   & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end), &
                   & rhostar(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                   & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
        @:ALLOCATE(p_diag(0:m_alloc, 0:n_alloc, 0:p_alloc), p_sys_rhs(0:m_alloc, 0:n_alloc, 0:p_alloc))
        @:ALLOCATE(p_guess(0:m_alloc, 0:n_alloc, 0:p_alloc), cond_x(-1:m_alloc, 0:n_alloc, 0:p_alloc))
        @:ALLOCATE(cond_y(0:m_alloc, -1:n_alloc, 0:p_alloc), cond_z(0:m_alloc, 0:n_alloc, -1:p_alloc))
        @:ALLOCATE(p_solved(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                   & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))

        ! Zeroed so that copying u_face over the whole buffer (s_projection_apply) never moves unset values
        u_face = 0._wp
        $:GPU_UPDATE(device='[u_face]')

        p_solved_sf(1)%sf => p_solved  ! Alias to reuse existing buffer population routine
        $:GPU_ENTER_DATA(copyin='[p_solved_sf(1)%sf]')
        $:GPU_ENTER_DATA(attach='[p_solved_sf(1)%sf]')
        @:ALLOCATE(solid(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                   & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end))
        solid = 0._stp
        $:GPU_UPDATE(device='[solid]')
        solid_sf(1)%sf => solid
        $:GPU_ENTER_DATA(copyin='[solid_sf(1)%sf]')
        $:GPU_ENTER_DATA(attach='[solid_sf(1)%sf]')

        #:for NORM_DIR, XYZ in [(1, 'x'), (2, 'y'), (3, 'z')]
            seam_lo(${NORM_DIR}$) = bc_${XYZ}$%beg >= 0 .or. bc_${XYZ}$%beg == BC_PERIODIC
            seam_hi(${NORM_DIR}$) = bc_${XYZ}$%end >= 0 .or. bc_${XYZ}$%end == BC_PERIODIC
            has_pres_out(${NORM_DIR}$) = .not. f_is_default(bc_${XYZ}$%pres_out) .and. num_dims >= ${NORM_DIR}$
            pres_out(${NORM_DIR}$) = merge(bc_${XYZ}$%pres_out, 0._wp, has_pres_out(${NORM_DIR}$))
        #:endfor
        $:GPU_UPDATE(device='[has_pres_out, pres_out, seam_lo, seam_hi, proj_woods_modulus]')
        call s_initialize_multigrid_module()

        @:ALLOCATE(bc_face_x(0:n, 0:p, 1:2), bc_face_y(0:merge(m, 0, n > 0), 0:p, 1:2), bc_face_z(0:merge(m, 0, p > 0), &
                   & 0:merge(n, 0, p > 0), 1:2))
        faces_ready = .false.
        call s_projection_set_bounds()

        well_balanced_st = surface_tension .and. surface_tension_model == surface_tension_model_csf
        $:GPU_UPDATE(device='[well_balanced_st]')
        if (well_balanced_st) then
            @:ALLOCATE(curv(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                   & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end, 1:2))
            @:ALLOCATE(grad_alpha(idwbuff_alloc(1)%beg:idwbuff_alloc(1)%end, idwbuff_alloc(2)%beg:idwbuff_alloc(2)%end, &
                   & idwbuff_alloc(3)%beg:idwbuff_alloc(3)%end, 0:3))
        else
            @:ALLOCATE(curv(0:0, 0:0, 0:0, 1:2), grad_alpha(0:0, 0:0, 0:0, 0:3))
        end if

        @:PROHIBIT(amr .and. num_procs > 1, "proj_method with amr runs on one rank: the composite pressure solve is not yet parallel")
        ! AMR: the base grid's state is frame 0; block k's is kept in frame k while another grid is being advanced
        if (amr) then
            do i = 1, 3
                seam_lo_base(i) = seam_lo(i); seam_hi_base(i) = seam_hi(i); has_pres_out_base(i) = has_pres_out(i)
            end do
            call s_frame_storage(0, idwbuff%beg, idwbuff%end)
        end if

    end subroutine s_initialize_projection_module

    !> Loop bounds of the current grid (the base grid, or an AMR block's while it is being advanced)
    impure subroutine s_projection_set_bounds()

        integer :: n_ghost

        do n_ghost = 1, 2
            ghost_bounds(:,n_ghost)%beg = 0
            ghost_bounds(1, n_ghost)%end = m
            ghost_bounds(2, n_ghost)%end = n
            ghost_bounds(3, n_ghost)%end = p
        end do
        #:for NORM_DIR, LAST in [(1, 'm'), (2, 'n'), (3, 'p')]
            if (num_dims >= ${NORM_DIR}$) then
                call s_set_bounds(${NORM_DIR}$, -1, ${LAST}$, face_bounds(:,${NORM_DIR}$))
                call s_set_bounds(${NORM_DIR}$, -1, -1, plane_bounds(:,${NORM_DIR}$, plane_ghost_lo))
                call s_set_bounds(${NORM_DIR}$, 0, 0, plane_bounds(:,${NORM_DIR}$, plane_first))
                call s_set_bounds(${NORM_DIR}$, ${LAST}$, ${LAST}$, plane_bounds(:,${NORM_DIR}$, plane_last))
                call s_set_bounds(${NORM_DIR}$, ${LAST}$ + 1, ${LAST}$ + 1, plane_bounds(:,${NORM_DIR}$, plane_ghost_hi))
                do n_ghost = 1, 2
                    ghost_bounds(${NORM_DIR}$, n_ghost)%beg = -n_ghost
                    ghost_bounds(${NORM_DIR}$, n_ghost)%end = ${LAST}$ + n_ghost
                end do
            end if
        #:endfor
        $:GPU_UPDATE(device='[face_bounds, plane_bounds, ghost_bounds]')

    end subroutine s_projection_set_bounds

    !> Storage of frame f over cells lo to hi (ghosts included), zeroed and unseeded, unless it already has that extent
    impure subroutine s_frame_storage(f, lo, hi)

        integer, intent(in) :: f, lo(3), hi(3)

        @:PROHIBIT(f > mga_max_blocks, "proj_method with amr: more blocks than mga_max_blocks")
        if (associated(frame_u(f)%v)) then
            if (all(lbound(frame_u(f)%v) == [lo, 1]) .and. all(ubound(frame_u(f)%v) == [hi, 2*num_dims])) return
            call s_frame_free(f)
        end if
        @:ALLOCATE(frame_u(f)%v(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3), 1:2*num_dims))
        @:ALLOCATE(frame_p(f)%v(0:max(hi(1) + lo(1), 0), 0:max(hi(2) + lo(2), 0), 0:max(hi(3) + lo(3), 0), 1:3))
        @:ACC_SETUP_mg_amr_grid(frame_u(f), frame_p(f))
        frame_u(f)%v = 0._wp
        frame_p(f)%v = 0._wp
        $:GPU_UPDATE(device='[frame_u(f)%v, frame_p(f)%v]')
        frame_ready(f) = .false.

    end subroutine s_frame_storage

    !> Release frame f
    impure subroutine s_frame_free(f)

        integer, intent(in) :: f

        if (associated(frame_u(f)%v)) then
            @:DEALLOCATE(frame_u(f)%v, frame_p(f)%v)
        end if
        frame_ready(f) = .false.

    end subroutine s_frame_free

    !> AMR: make frame f the projection's working state (0: the base grid; k: block k, whose grid the caller has swapped in). The
    !! arrays that outlive a call (the face velocities, the stage and step-start pressures and the pressure rate) are kept per
    !! frame. A block's edges are coarse-fine faces: coupled, as a rank seam is, to ghosts the composite solve fills
    impure subroutine s_projection_frame(f)

        integer, intent(in) :: f
        integer             :: i, j, k, l, f_old, j0, j1, k0, k1, l0, l1, mx, nx, px

        if (f == cur_frame) return
        f_old = cur_frame
        call s_frame_storage(f, idwbuff%beg, idwbuff%end)

        j0 = lbound(frame_u(f_old)%v, 1); j1 = ubound(frame_u(f_old)%v, 1)
        k0 = lbound(frame_u(f_old)%v, 2); k1 = ubound(frame_u(f_old)%v, 2)
        l0 = lbound(frame_u(f_old)%v, 3); l1 = ubound(frame_u(f_old)%v, 3)
        mx = ubound(frame_p(f_old)%v, 1); nx = ubound(frame_p(f_old)%v, 2); px = ubound(frame_p(f_old)%v, 3)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]', firstprivate='[f_old, mx, nx, px]')
        do l = l0, l1
            do k = k0, k1
                do j = j0, j1
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, num_dims
                        frame_u(f_old)%v(j, k, l, i) = u_face(j, k, l, i)
                        frame_u(f_old)%v(j, k, l, num_dims + i) = u0_face(j, k, l, i)
                    end do
                    if (j >= 0 .and. k >= 0 .and. l >= 0 .and. j <= mx .and. k <= nx .and. l <= px) then
                        frame_p(f_old)%v(j, k, l, 1) = p_stage(j, k, l)
                        frame_p(f_old)%v(j, k, l, 2) = p_step0(j, k, l)
                        frame_p(f_old)%v(j, k, l, 3) = p_rate(j, k, l)
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        j0 = idwbuff(1)%beg; j1 = idwbuff(1)%end
        k0 = idwbuff(2)%beg; k1 = idwbuff(2)%end
        l0 = idwbuff(3)%beg; l1 = idwbuff(3)%end
        mx = m; nx = n; px = p
        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]', firstprivate='[f, mx, nx, px]')
        do l = l0, l1
            do k = k0, k1
                do j = j0, j1
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, num_dims
                        u_face(j, k, l, i) = frame_u(f)%v(j, k, l, i)
                        u0_face(j, k, l, i) = frame_u(f)%v(j, k, l, num_dims + i)
                    end do
                    if (j >= 0 .and. k >= 0 .and. l >= 0 .and. j <= mx .and. k <= nx .and. l <= px) then
                        p_stage(j, k, l) = frame_p(f)%v(j, k, l, 1)
                        p_step0(j, k, l) = frame_p(f)%v(j, k, l, 2)
                        p_rate(j, k, l) = frame_p(f)%v(j, k, l, 3)
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        frame_ready(f_old) = faces_ready
        faces_ready = frame_ready(f)
        cur_frame = f
        block_frame = f > 0
        frame_lo = merge(amr_isect_lo, 0, block_frame .and. [1, 2, 3] <= num_dims)
        frame_ratio = amr_ref_ratio
        do i = 1, 3
            seam_lo(i) = block_frame .or. seam_lo_base(i)
            seam_hi(i) = block_frame .or. seam_hi_base(i)
            has_pres_out(i) = has_pres_out_base(i) .and. .not. block_frame
        end do
        $:GPU_UPDATE(device='[block_frame, frame_lo, frame_ratio, seam_lo, seam_hi, has_pres_out]')
        call s_projection_set_bounds()

    end subroutine s_projection_frame

    !> Whether the face between cell (j, k, l) and the next one in direction dir is a coarse-fine face. From the coarse side: one
    !! of its two cells lies under a child block. From the fine side: a block's edge, unless it is shared with another block of
    !! its level, since both then compute the same face. The stage-lag correction skips these faces: its fluxes are not in the AMR
    !! flux registers
    pure function f_edge_face(dir, j, k, l) result(edge)

        $:GPU_ROUTINE(function_name='f_edge_face', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: dir, j, k, l
        logical             :: edge
        integer             :: idx(3), last(3), cell(3), i

        idx = [j, k, l]
        idx(dir) = idx(dir) + 1
        edge = (mga_grid(frame_id)%v(j, k, l, mga_own) > 0.5_wp) .neqv. (mga_grid(frame_id)%v(idx(1), idx(2), idx(3), &
                & mga_own) > 0.5_wp)
        if (block_frame .and. .not. edge) then
            idx = [j, k, l]; last = [m, n, p]
            if (idx(dir) == -1 .or. idx(dir) == last(dir)) then
                ! The parent's cell under the ghost across the face
                if (idx(dir) == last(dir)) idx(dir) = idx(dir) + 1
                cell = 0
                do i = 1, num_dims
                    cell(i) = frame_lo(i) + floor(real(idx(i), wp)/real(frame_ratio, wp))
                end do
                edge = mga_grid(frame_par)%v(cell(1), cell(2), cell(3), mga_own) < 0.5_wp
            end if
        end if

    end function f_edge_face

    !> Before a regrid replaces the blocks: put the working state back in the base grid's frame and keep the blocks' layout
    impure subroutine s_projection_regrid_begin()

        integer :: g, par, lo(3)

        call s_projection_frame(0)
        old_blocks = min(amr_num_blocks, mga_max_blocks)
        do g = 1, old_blocks
            call s_mga_block_geometry(g, old_lev(g), par, lo, old_org(:,g), old_last(:,g))
        end do

    end subroutine s_projection_regrid_begin

    !> After a regrid: seed the new blocks' face velocity, which transports their next stage. Coarsest level first, a fine face
    !! takes its parent's face velocity, constant across a parent face and linear between two, so each fine cell keeps its parent
    !! cell's divergence; a face an old block of the same level held keeps that block's value. The composite solve's grids are
    !! rebuilt on their next use
    impure subroutine s_projection_regrid_end()

        integer  :: g, o, d, i, j, k, l, ratio, q, lev, par, max_lev, j0, j1, k0, k1, l0, l1
        integer  :: lo(3), org(3), last(3), blo(3), bhi(3), idx(3), cell(3), sh(3), olast(3)
        real(wp) :: frac, val
        logical  :: seeded

        ratio = amr_ref_ratio
        call s_finalize_multigrid_amr()
        @:PROHIBIT(amr_num_blocks > mga_max_blocks, "proj_method with amr: more blocks than mga_max_blocks")
        seeded = faces_ready  ! the base grid's; before the first stage every frame is seeded from the cell velocities instead
        max_lev = merge(maxval(amr_block_level(1:amr_num_blocks)), 0, seeded)
        if (seeded) call s_regrid_storage(0, idwbuff%beg, idwbuff%end)
        do lev = merge(0, 1, seeded), max_lev
            do g = merge(1, 0, lev > 0), merge(amr_num_blocks, 0, lev > 0)
                if (lev == 0) then
                    ! The base grid's own faces, the source of level 1
                    j0 = idwbuff(1)%beg; j1 = idwbuff(1)%end
                    k0 = idwbuff(2)%beg; k1 = idwbuff(2)%end
                    l0 = idwbuff(3)%beg; l1 = idwbuff(3)%end
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[d, j, k, l]')
                    do l = l0, l1
                        do k = k0, k1
                            do j = j0, j1
                                $:GPU_LOOP(parallelism='[seq]')
                                do d = 1, num_dims
                                    regrid_u(0)%v(j, k, l, d) = u_face(j, k, l, d)
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                    cycle
                end if
                if (amr_block_level(g) /= lev) cycle
                call s_mga_block_geometry(g, i, par, lo, org, last)
                blo = merge(-buff_size, 0, [1, 2, 3] <= num_dims)
                bhi = last - blo
                call s_regrid_storage(g, blo, bhi)
                j0 = -1; j1 = last(1)
                k0 = merge(-1, 0, num_dims > 1); k1 = last(2)
                l0 = merge(-1, 0, num_dims > 2); l1 = last(3)
                $:GPU_PARALLEL_LOOP(collapse=3, private='[d, i, j, k, l, q, idx, cell, frac, val]', firstprivate='[g, par, &
                                    & ratio]', copyin='[lo]')
                do l = l0, l1
                    do k = k0, k1
                        do j = j0, j1
                            $:GPU_LOOP(parallelism='[seq]')
                            do d = 1, num_dims
                                idx = [j, k, l]
                                idx(d) = 0
                                if (idx(1) >= 0 .and. idx(2) >= 0 .and. idx(3) >= 0) then
                                    idx = [j, k, l]
                                    cell = lo
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_dims
                                        cell(i) = lo(i) + idx(i)/ratio
                                    end do
                                    q = idx(d) + 1
                                    cell(d) = lo(d) - 1 + q/ratio
                                    frac = real(mod(q, ratio), wp)/real(ratio, wp)
                                    val = regrid_u(par)%v(cell(1), cell(2), cell(3), d)
                                    cell(d) = cell(d) + 1
                                    if (frac > 0._wp) val = (1._wp - frac)*val + frac*regrid_u(par)%v(cell(1), cell(2), cell(3), d)
                                    regrid_u(g)%v(j, k, l, d) = val
                                end if
                            end do
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
                do o = 1, old_blocks
                    if (old_lev(o) /= lev .or. .not. associated(frame_u(o)%v) .or. .not. frame_ready(o)) cycle
                    sh = org - old_org(:,o)
                    olast = old_last(:,o)
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[d, j, k, l, idx]', firstprivate='[g, o]', copyin='[sh, olast]')
                    do l = l0, l1
                        do k = k0, k1
                            do j = j0, j1
                                $:GPU_LOOP(parallelism='[seq]')
                                do d = 1, num_dims
                                    ! The same face in the old block, if it has it: its own cells' faces, low edge included
                                    idx = [j + sh(1), k + sh(2), l + sh(3)]
                                    if (idx(d) >= -1 .and. idx(d) <= olast(d)) then
                                        idx(d) = 0
                                        if (idx(1) >= 0 .and. idx(2) >= 0 .and. idx(3) >= 0 .and. idx(1) <= olast(1) &
                                            & .and. idx(2) <= olast(2) .and. idx(3) <= olast(3)) then
                                            idx = [j + sh(1), k + sh(2), l + sh(3)]
                                            regrid_u(g)%v(j, k, l, d) = frame_u(o)%v(idx(1), idx(2), idx(3), d)
                                        end if
                                    end if
                                end do
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end do
            end do
        end do

        do g = 1, mga_max_blocks
            call s_frame_free(g)
        end do
        do g = 1, merge(amr_num_blocks, 0, seeded)
            call s_frame_storage(g, lbound(regrid_u(g)%v), ubound(regrid_u(g)%v))
            j0 = lbound(regrid_u(g)%v, 1); j1 = ubound(regrid_u(g)%v, 1)
            k0 = lbound(regrid_u(g)%v, 2); k1 = ubound(regrid_u(g)%v, 2)
            l0 = lbound(regrid_u(g)%v, 3); l1 = ubound(regrid_u(g)%v, 3)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[d, j, k, l]', firstprivate='[g]')
            do l = l0, l1
                do k = k0, k1
                    do j = j0, j1
                        $:GPU_LOOP(parallelism='[seq]')
                        do d = 1, num_dims
                            frame_u(g)%v(j, k, l, d) = regrid_u(g)%v(j, k, l, d)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            frame_ready(g) = .true.
        end do
        do g = 0, merge(amr_num_blocks, -1, seeded)
            @:DEALLOCATE(regrid_u(g)%v)
        end do

    end subroutine s_projection_regrid_end

    !> Zeroed storage for a regrid's face velocities on grid g, over cells lo to hi
    impure subroutine s_regrid_storage(g, lo, hi)

        integer, intent(in) :: g, lo(3), hi(3)

        @:ALLOCATE(regrid_u(g)%v(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3), 1:2*num_dims))
        @:ACC_SETUP_mg_amr_grid(regrid_u(g))
        regrid_u(g)%v = 0._wp
        $:GPU_UPDATE(device='[regrid_u(g)%v]')

    end subroutine s_regrid_storage

    !> The blocks' ghost shifts for the composite solve, from the densities the grids handed it (slot mga_rho). A ghost's pressure
    !! is its parent's pressure interpolated to it (m_multigrid_amr) plus, per direction, the body force over its offset off (in
    !! parent cells) from its parent cell, on the difference between its own density and the parent face's: the interpolated part
    !! is then only what the parent's face balance leaves, and a fluid at rest stays at rest across a block's edge. Run on the
    !! base grid, whose cell widths give every level's
    subroutine s_block_shifts(accel)

        real(wp), dimension(3), intent(in) :: accel
        integer                            :: g, i, j, k, l, ratio, nx, ny, nz, gy, gz, pg, scale, c0
        integer                            :: lo(3), org(3), cell(3), nbr(3), idx(3)
        real(wp)                           :: off, width, shift

        ratio = amr_ref_ratio
        do g = 1, amr_num_blocks
            pg = mga_par(g)
            lo = mga_lo(:,g)
            org = mga_org(:,g)
            scale = ratio**mga_lev(g)
            nx = mga_last(1, g)
            ny = mga_last(2, g)
            nz = mga_last(3, g)
            gy = merge(1, 0, ny > 0)
            gz = merge(1, 0, nz > 0)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, cell, nbr, idx, off, width, shift, c0]', firstprivate='[ratio, &
                                & scale, g, pg]', copyin='[accel, lo, org]')
            do l = -gz, nz + gz
                do k = -gy, ny + gy
                    do j = -1, nx + 1
                        if (j < 0 .or. j > nx .or. k < 0 .or. k > ny .or. l < 0 .or. l > nz) then
                            idx = [j, k, l]
                            cell = lo
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_dims
                                cell(i) = lo(i) + floor(real(idx(i), wp)/real(ratio, wp))
                            end do
                            shift = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_dims
                                off = (real(modulo(idx(i), ratio), wp) + 0.5_wp)/real(ratio, wp) - 0.5_wp
                                ! The parent cell's width, from the base cell it lies in
                                c0 = (org(i) + idx(i))/scale
                                if (i == 1) width = dx(c0)
                                if (i == 2) width = dy(c0)
                                if (i == 3) width = dz(c0)
                                width = width*real(ratio, wp)/real(scale, wp)
                                nbr = cell
                                nbr(i) = cell(i) + merge(1, -1, off > 0._wp)
                                shift = shift + accel(i)*off*width*(mga_grid(g)%v(j, k, l, &
                                    & mga_rho) - 0.5_wp*(mga_grid(pg)%v(cell(1), cell(2), cell(3), &
                                    & mga_rho) + mga_grid(pg)%v(nbr(1), nbr(2), nbr(3), mga_rho)))
                            end do
                            ! A ghost inside another block takes that block's pressure as it is
                            if (mga_grid(pg)%v(cell(1), cell(2), cell(3), mga_own) > 0.5_wp) shift = 0._wp
                            mga_grid(g)%v(j, k, l, mga_h) = shift
                        end if
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end subroutine s_block_shifts

    !> The working frame's face velocity on its child blocks' edges: the mean of the fine faces' predictor (kept in the blocks'
    !! frames) less, once solved (tau > 0), the composite solve's flux through the face. Both levels then move the same volume
    !! through an edge
    subroutine s_sync_edge_faces(tau)

        real(wp), intent(in) :: tau
        integer              :: g, d, side, j, k, l, a, b, c, ratio, fine_face, kids, j0, j1, k0, k1, l0, l1, r1, r2, r3, pf
        integer              :: lo(3), hi(3), flo(3), fhi(3), rr(3), fi(3)
        real(wp)             :: total, area

        ratio = amr_ref_ratio
        kids = ratio**(num_dims - 1)
        pf = cur_frame
        do g = 1, amr_num_blocks
            if (mga_last(1, g) < 0 .or. mga_par(g) /= pf .or. mga_lev(g) == 0) cycle
            call s_mga_block_cells(g, lo, hi)
            do d = 1, num_dims
                rr = merge(ratio - 1, 0, [1, 2, 3] <= num_dims)
                rr(d) = 0
                do side = 1, 2
                    flo = lo
                    fhi = hi
                    flo(d) = merge(lo(d) - 1, hi(d), side == 1)
                    fhi(d) = flo(d)
                    fine_face = merge(-1, mga_last(d, g), side == 1)
                    j0 = flo(1); j1 = fhi(1)
                    k0 = flo(2); k1 = fhi(2)
                    l0 = flo(3); l1 = fhi(3)
                    r1 = rr(1); r2 = rr(2); r3 = rr(3)
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, a, b, c, fi, total, area]', firstprivate='[ratio, kids, &
                                        & fine_face, d, g, pf, tau]', copyin='[lo]')
                    do l = l0, l1
                        do k = k0, k1
                            do j = j0, j1
                                total = 0._wp
                                $:GPU_LOOP(parallelism='[seq]')
                                do c = 0, r3
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do b = 0, r2
                                        $:GPU_LOOP(parallelism='[seq]')
                                        do a = 0, r1
                                            fi = [ratio*(j - lo(1)) + a, ratio*(k - lo(2)) + b, ratio*(l - lo(3)) + c]
                                            fi(d) = fine_face
                                            total = total + frame_u(g)%v(fi(1), fi(2), fi(3), d)
                                        end do
                                    end do
                                end do
                                u_face(j, k, l, d) = total/real(kids, wp)
                                if (tau > 0._wp) then
                                    area = 1._wp
                                    if (d /= 1) area = area*dx(j)
                                    if (num_dims > 1 .and. d /= 2) area = area*dy(k)
                                    if (num_dims > 2 .and. d /= 3) area = area*dz(l)
                                    u_face(j, k, l, d) = u_face(j, k, l, d) - tau*mga_grid(pf)%v(j, k, l, mga_flux + d)/area
                                end if
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end do
            end do
        end do

    end subroutine s_sync_edge_faces

    !> The working frame's solved pressure, ghosts included, from the composite solve
    subroutine s_composite_pressure()

        integer :: j, k, l, g

        g = cur_frame
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', firstprivate='[g]')
        do l = ghost_bounds(3, 1)%beg, ghost_bounds(3, 1)%end
            do k = ghost_bounds(2, 1)%beg, ghost_bounds(2, 1)%end
                do j = ghost_bounds(1, 1)%beg, ghost_bounds(1, 1)%end
                    p_solved(j, k, l) = real(mga_grid(g)%v(j, k, l, mga_x), stp)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_composite_pressure

    !> Copy the boundary code of each domain face from bc_type, on the host where pre-process left it
    impure subroutine s_projection_face_codes(bc_type)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        integer                                                    :: side

        do side = 1, 2
            bc_face_x(:,:,side) = int(bc_type(1, side)%sf(0,:,:))
            if (num_dims > 1) bc_face_y(:,:,side) = int(bc_type(2, side)%sf(0:m,0,:))
            if (num_dims > 2) bc_face_z(:,:,side) = int(bc_type(3, side)%sf(0:m,0:n,0))
        end do
        $:GPU_UPDATE(device='[bc_face_x, bc_face_y, bc_face_z]')

    end subroutine s_projection_face_codes

    !> Face velocity from the average of the cell velocities either side (primitive velocities, with ghosts)
    subroutine s_projection_init_faces(q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer                                             :: mom_idx, j, k, l

        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            u_face(j, k, l, ${NORM_DIR}$) = 0.5_wp*(real(q_prim_vf(mom_idx)%sf(j, k, l), &
                                   & wp) + real(q_prim_vf(mom_idx)%sf(${SF(' + 1')}$), wp))
                            if (f_wall_face(f_face_bc(${NORM_DIR}$, j, k, l))) u_face(j, k, l, ${NORM_DIR}$) = 0._wp
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor
        if (ib) call s_ib_faces()

    end subroutine s_projection_init_faces

    !> Mark the immersed-boundary cells, ghosts included, from the ghost-cell method's markers
    impure subroutine s_build_solid(bc_type)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        integer                                                    :: j, k, l

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    solid(j, k, l) = merge(1._stp, 0._stp, ib_markers%sf(j, k, l) /= 0)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        call s_populate_scalar_buffers(bc_type, solid_sf)

    end subroutine s_build_solid

    !> Normal velocity vanishes on faces touching a stationary immersed boundary, except a reacting surface's Stefan velocity
    !! (ib_vblow) on the faces its ghost cells share with the gas, which feeds the gas the gasified mass
    subroutine s_ib_faces()

        real(wp) :: solid_a, solid_b
        logical  :: blow
        integer  :: j, k, l

        blow = ib_blowing  ! a host flag, firstprivate below
        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, solid_a, solid_b]', firstprivate='[blow]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            solid_a = real(solid(j, k, l), wp); solid_b = real(solid(${SF(' + 1')}$), wp)
                            if (solid_a + solid_b > 0.5_wp) then
                                u_face(j, k, l, ${NORM_DIR}$) = 0._wp
                                if (blow .and. solid_a + solid_b < 1.5_wp) u_face(j, k, l, &
                                    & ${NORM_DIR}$) = solid_a*real(ib_vblow(${NORM_DIR}$)%sf(j, k, l), &
                                    & wp) + solid_b*real(ib_vblow(${NORM_DIR}$)%sf(${SF(' + 1')}$), wp)
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_ib_faces

    !> 1 on a face between two fluid cells, 0 where either is an immersed-boundary cell, which the pressure sees as a wall
    pure function f_open_face(j, k, l, j2, k2, l2) result(w)

        $:GPU_ROUTINE(function_name='f_open_face', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: j, k, l, j2, k2, l2
        real(wp)            :: w

        w = real((1._stp - solid(j, k, l))*(1._stp - solid(j2, k2, l2)), wp)

    end function f_open_face

    !> A Dirichlet (-17) face carries the normal velocity of its ghost cell, which s_dirichlet sets from the boundary buffer and its
    !! inflow ramp
    subroutine s_dirichlet_faces(q_prim_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer                                             :: mom_idx, j, k, l

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                #:for S, IP, GHOST in [(1, 'plane_ghost_lo', ''), (2, 'plane_last', ' + 1')]
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                    do l = plane_bounds(3, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(3, ${NORM_DIR}$, ${IP}$)%end
                        do k = plane_bounds(2, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(2, ${NORM_DIR}$, ${IP}$)%end
                            do j = plane_bounds(1, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(1, ${NORM_DIR}$, ${IP}$)%end
                                if (bc_face_${XYZ}$(${BC_COORDS}$, ${S}$) == BC_DIRICHLET) then
                                    u_face(j, k, l, ${NORM_DIR}$) = real(q_prim_vf(mom_idx)%sf(${SF(GHOST)}$), wp)
                                end if
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                #:endfor
            end if
        #:endfor

    end subroutine s_dirichlet_faces

    !> Boundary code of the face between cell (j, k, l) and the next one in direction dir: 0 inside the domain and on rank seams
    pure function f_face_bc(dir, j, k, l) result(code)

        $:GPU_ROUTINE(function_name='f_face_bc', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: dir, j, k, l
        integer             :: code

        code = 0
        if (block_frame) return
        select case (dir)
        case (1)
            if (j == -1) code = bc_face_x(k, l, 1)
            if (j == m) code = bc_face_x(k, l, 2)
        case (2)
            if (k == -1) code = bc_face_y(j, l, 1)
            if (k == n) code = bc_face_y(j, l, 2)
        case (3)
            if (l == -1) code = bc_face_z(j, k, 1)
            if (l == p) code = bc_face_z(j, k, 2)
        end select

    end function f_face_bc

    !> Advective RHS of one direction sweep, upwinded on the face velocity; energy is rebuilt from p after the pressure solve
    subroutine s_projection_rhs(id, qL_prim_rs_vf, qR_prim_rs_vf, q_prim_vf, rhs_vf, bc_type)

        integer, intent(in) :: id
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(in) :: qL_prim_rs_vf, qR_prim_rs_vf
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        type(scalar_field), dimension(sys_size), intent(inout) :: rhs_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp) :: u_f, alpha_up, alpha_rho_up, mass_flux
        logical :: upwind_l, near_ib, ib_on
        integer :: i, j, k, l, offs, recon_width

        if (id == 1) then
            if (amr) call s_projection_frame(merge(amr_cur, 0, amr_in_fine_advance))
            ! A reacting surface's blowing, which s_ib_faces puts on the faces its ghost cells share with the gas, at rank seams too
            if (ib_blowing) then
                do i = 1, num_dims
                    call s_populate_scalar_buffers(bc_type, ib_vblow(i:i))
                end do
            end if
            if (.not. faces_ready) then
                if (.not. block_frame) call s_projection_face_codes(bc_type)
                if (ib) call s_build_solid(bc_type)
                call s_projection_init_faces(q_prim_vf)
                faces_ready = .true.
            end if
            $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        divu_face(j, k, l) = f_div_u_face(j, k, l)
                        p_stage(j, k, l) = real(q_prim_vf(eqn_idx%E)%sf(j, k, l), wp)
                        ! Transport sources q*div(u), which make alpha and p advect rather than compress
                        p_rate(j, k, l) = p_stage(j, k, l)*divu_face(j, k, l)
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, sys_size
                            rhs_vf(i)%sf(j, k, l) = 0._stp
                        end do
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = eqn_idx%adv%beg, eqn_idx%adv%end
                            rhs_vf(i)%sf(j, k, l) = real(real(q_prim_vf(i)%sf(j, k, l), wp)*divu_face(j, k, l), stp)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            if (.not. block_frame) call s_dirichlet_faces(q_prim_vf)
        end if

        ! Reconstruction stencil half-width, for the immersed-boundary fallback below
        recon_width = merge(weno_polyn, muscl_polyn, recon_type == recon_type_weno)
        ib_on = ib  ! a host flag; its device copy is not kept current

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (id == ${NORM_DIR}$) then
                ! Face fluxes. Left state of a face is the right edge of the cell before it, right state the left edge of the next
                $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, offs, u_f, alpha_up, alpha_rho_up, mass_flux, upwind_l, &
                                    & near_ib]', firstprivate='[recon_width, ib_on]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            u_f = u_face(j, k, l, ${NORM_DIR}$)
                            upwind_l = u_f >= 0._wp
                            ! Where the upwind cell's reconstruction stencil reaches into an immersed boundary, its face states
                            ! mix in the ghost-cell values; take the upwind cell's own state there instead
                            near_ib = .false.
                            if (ib_on) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do offs = -recon_width, recon_width
                                    if (upwind_l) then
                                        near_ib = near_ib .or. solid(${SF(' + offs')}$) > 0.5_stp
                                    else
                                        near_ib = near_ib .or. solid(${SF(' + 1 + offs')}$) > 0.5_stp
                                    end if
                                end do
                            end if
                            mass_flux = 0._wp
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_fluids
                                ! Upwind the partial densities directly: alpha_rho/alpha is a ratio of round-off where a phase
                                ! vanishes, and injects mass
                                if (near_ib .and. upwind_l) then
                                    alpha_up = real(q_prim_vf(eqn_idx%adv%beg + i - 1)%sf(j, k, l), wp)
                                    alpha_rho_up = real(q_prim_vf(i)%sf(j, k, l), wp)
                                else if (near_ib) then
                                    alpha_up = real(q_prim_vf(eqn_idx%adv%beg + i - 1)%sf(${SF(' + 1')}$), wp)
                                    alpha_rho_up = real(q_prim_vf(i)%sf(${SF(' + 1')}$), wp)
                                else if (upwind_l) then
                                    alpha_up = qL_prim_rs_vf(j, k, l, eqn_idx%adv%beg + i - 1)
                                    alpha_rho_up = qL_prim_rs_vf(j, k, l, i)
                                else
                                    alpha_up = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%adv%beg + i - 1)
                                    alpha_rho_up = qR_prim_rs_vf(${SF(' + 1')}$, i)
                                end if
                                flux_rs_vf(j, k, l, eqn_idx%adv%beg + i - 1) = alpha_up*u_f
                                flux_rs_vf(j, k, l, i) = alpha_rho_up*u_f
                                mass_flux = mass_flux + alpha_rho_up*u_f
                            end do
                            ! Momentum rides on the summed mass flux, so mass and momentum move with one operator
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_dims
                                if (near_ib .and. upwind_l) then
                                    flux_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = mass_flux*real(q_prim_vf(eqn_idx%mom%beg + i &
                                                & - 1)%sf(j, k, l), wp)
                                else if (near_ib) then
                                    flux_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = mass_flux*real(q_prim_vf(eqn_idx%mom%beg + i &
                                                & - 1)%sf(${SF(' + 1')}$), wp)
                                else if (upwind_l) then
                                    flux_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = mass_flux*qL_prim_rs_vf(j, k, l, &
                                                & eqn_idx%mom%beg + i - 1)
                                else
                                    flux_rs_vf(j, k, l, eqn_idx%mom%beg + i - 1) = mass_flux*qR_prim_rs_vf(${SF(' + 1')}$, &
                                                & eqn_idx%mom%beg + i - 1)
                                end if
                            end do
                            #:if chemistry
                                ! Species ride the mass flux with their upwind mass fraction, so their sum stays the density
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = eqn_idx%species%beg, eqn_idx%species%end
                                    if (near_ib .and. upwind_l) then
                                        alpha_up = real(q_prim_vf(i)%sf(j, k, l), wp)
                                    else if (near_ib) then
                                        alpha_up = real(q_prim_vf(i)%sf(${SF(' + 1')}$), wp)
                                    else if (upwind_l) then
                                        alpha_up = qL_prim_rs_vf(j, k, l, i)
                                    else
                                        alpha_up = qR_prim_rs_vf(${SF(' + 1')}$, i)
                                    end if
                                    flux_rs_vf(j, k, l, i) = mass_flux*alpha_up
                                end do
                            #:endif
                            if (near_ib .and. upwind_l) then
                                face_flux(j, k, l) = u_f*real(q_prim_vf(eqn_idx%E)%sf(j, k, l), wp)
                            else if (near_ib) then
                                face_flux(j, k, l) = u_f*real(q_prim_vf(eqn_idx%E)%sf(${SF(' + 1')}$), wp)
                            else if (upwind_l) then
                                face_flux(j, k, l) = u_f*qL_prim_rs_vf(j, k, l, eqn_idx%E)
                            else
                                face_flux(j, k, l) = u_f*qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%E)
                            end if
                            ! AMR refluxes every equation's flux, and the volume fractions' source through the face velocity
                            flux_rs_vf(j, k, l, eqn_idx%E) = 0._wp
                            if (amr) flux_src_rs_vf(j, k, l, eqn_idx%adv%beg) = u_f
                            ! The color function is not reconstructed; upwind its cell value
                            if (surface_tension) then
                                if (upwind_l) then
                                    flux_rs_vf(j, k, l, eqn_idx%c) = u_f*real(q_prim_vf(eqn_idx%c)%sf(j, k, l), wp)
                                else
                                    flux_rs_vf(j, k, l, eqn_idx%c) = u_f*real(q_prim_vf(eqn_idx%c)%sf(${SF(' + 1')}$), wp)
                                end if
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, sys_size
                                ! Energy is rebuilt from the solved pressure, not transported
                                if (i /= eqn_idx%E .and. .not. (model_eqns == model_eqns_6eq .and. i >= eqn_idx%int_en%beg &
                                    & .and. i <= eqn_idx%int_en%end)) then
                                    rhs_vf(i)%sf(j, k, l) = rhs_vf(i)%sf(j, k, l) + real((flux_rs_vf(${SF(' - 1')}$, &
                                           & i) - flux_rs_vf(j, k, l, i))/d${XYZ}$(${SV}$), stp)
                                end if
                            end do
                            p_rate(j, k, l) = p_rate(j, k, l) + (face_flux(${SF(' - 1')}$) - face_flux(j, k, l))/d${XYZ}$(${SV}$)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_rhs

    !> Face data that the viscous and capillary source fluxes otherwise take from a Riemann solve: interface Reynolds numbers, the
    !! mean face velocity, and for surface tension the face velocity whose divergence makes the color function advect
    subroutine s_projection_face_props(id, qL_prim_rs_vf, qR_prim_rs_vf)

        integer, intent(in)                                                                 :: id
        real(wp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:), intent(in) :: qL_prim_rs_vf, qR_prim_rs_vf

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_L, alpha_R
        #:else
            real(wp), dimension(num_fluids) :: alpha_L, alpha_R
        #:endif
        real(wp), dimension(2) :: Re_L, Re_R
        integer                :: i, j, k, l

        #:if chemistry
            real(wp), dimension(num_species) :: Ys_L, Ys_R
            real(wp)                         :: T_L, T_R, mol_weight
        #:endif

        #:for NORM_DIR, STENCIL_VAR, COORDS in &
                [(1, 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (id == ${NORM_DIR}$) then
                #:if chemistry
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, alpha_L, alpha_R, Re_L, Re_R, Ys_L, Ys_R, T_L, T_R, &
                                        & mol_weight]')
                #:else
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, alpha_L, alpha_R, Re_L, Re_R]')
                #:endif
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            if (viscous) then
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, num_fluids
                                    alpha_L(i) = qL_prim_rs_vf(j, k, l, eqn_idx%adv%beg + i - 1)
                                    alpha_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%adv%beg + i - 1)
                                end do
                                call s_compute_interface_reynolds(alpha_L, Re_L)
                                call s_compute_interface_reynolds(alpha_R, Re_R)
                                #:if chemistry
                                    ! A reacting mixture's viscosity is its transport model's, at each face state's T and Y
                                    $:GPU_LOOP(parallelism='[seq]')
                                    do i = 1, num_species
                                        Ys_L(i) = qL_prim_rs_vf(j, k, l, eqn_idx%species%beg + i - 1)
                                        Ys_R(i) = qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%species%beg + i - 1)
                                    end do
                                    call get_mixture_molecular_weight(Ys_L, mol_weight)
                                    T_L = qL_prim_rs_vf(j, k, l, eqn_idx%E)*mol_weight/(gas_constant*qL_prim_rs_vf(j, k, l, 1))
                                    call get_mixture_molecular_weight(Ys_R, mol_weight)
                                    T_R = qR_prim_rs_vf(${SF(' + 1')}$, &
                                                         & eqn_idx%E)*mol_weight/(gas_constant*qR_prim_rs_vf(${SF(' + 1')}$, 1))
                                    call compute_viscosity_and_inversion(T_L, Ys_L, T_R, Ys_R, Re_L(1), Re_R(1))
                                #:endif
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, 2
                                    Re_avg_rs_vf(j, k, l, i) = 2._wp/(1._wp/Re_L(i) + 1._wp/Re_R(i))
                                end do
                            end if
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_vels
                                vel_src_rs_vf(j, k, l, i) = 0.5_wp*(qL_prim_rs_vf(j, k, l, &
                                               & eqn_idx%mom%beg + i - 1) + qR_prim_rs_vf(${SF(' + 1')}$, eqn_idx%mom%beg + i - 1))
                            end do
                            if (surface_tension) flux_src_rs_vf(j, k, l, eqn_idx%adv%beg) = u_face(j, k, l, ${NORM_DIR}$)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_face_props

    !> Pressure rate of energy and species rates e_rate and y_rate at fixed density. At fixed alpha and phase densities d(rho e) =
    !! Gamma dp, so e_rate/Gamma; a reacting mixture's p(rho e, rho Y_k) is differenced the same way: R/cv per energy, R_k T -
    !! (R/cv) e_k per species
    function f_pressure_rate(q_prim_vf, j, k, l, e_rate, y_rate) result(dp)

        $:GPU_ROUTINE(function_name='f_pressure_rate', parallelism='[seq]', cray_inline=True)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        integer, intent(in)                                 :: j, k, l
        real(wp), intent(in)                                :: e_rate
        real(wp), dimension(num_species), intent(in)        :: y_rate
        real(wp)                                            :: dp, rho, gamma, pi_inf, qv
        integer                                             :: i

        #:if chemistry
            real(wp), dimension(num_species) :: rho_Y, Ys, h_RT
            real(wp)                         :: R_mix, T, cv
        #:endif
        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids) :: alpha_rho, alpha
        #:endif

        #:if chemistry
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, num_species
                rho_Y(i) = real(q_prim_vf(1)%sf(j, k, l)*q_prim_vf(eqn_idx%species%beg + i - 1)%sf(j, k, l), wp)
            end do
            call s_chem_mixture(rho_Y, real(q_prim_vf(eqn_idx%E)%sf(j, k, l), wp), rho, Ys, R_mix, T, cv)
            call get_species_enthalpies_rt(T, h_RT)
            dp = e_rate*R_mix/cv
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, num_species
                dp = dp + gas_constant*T/molecular_weights(i)*(1._wp + R_mix/cv*(1._wp - h_RT(i)))*y_rate(i)
            end do
        #:else
            call s_compute_species_fraction(q_prim_vf, j, k, l, alpha_rho, alpha)
            call s_compute_mixture_coefficients(alpha_rho, alpha, rho, gamma, pi_inf, qv)
            dp = e_rate/gamma
        #:endif

    end function f_pressure_rate

    !> Diffusive heating of one sweep from the source fluxes (energy -k dT/dn, plus species and their enthalpy with chemistry):
    !! p_rate gains f_pressure_rate of their divergence, and the energy rebuilt from p carries it
    subroutine s_projection_heat(id, q_prim_vf)

        integer, intent(in)                                 :: id
        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf
        real(wp)                                            :: e_rate
        real(wp), dimension(num_species)                    :: y_rate
        integer                                             :: i, j, k, l

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (id == ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, e_rate, y_rate]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            e_rate = (flux_src_rs_vf(${SF(' - 1')}$, eqn_idx%E) - flux_src_rs_vf(j, k, l, &
                                      & eqn_idx%E))/d${XYZ}$(${SV}$)
                            y_rate = 0._wp
                            #:if chemistry
                                $:GPU_LOOP(parallelism='[seq]')
                                do i = 1, num_species
                                    y_rate(i) = (flux_src_rs_vf(${SF(' - 1')}$, &
                                           & eqn_idx%species%beg + i - 1) - flux_src_rs_vf(j, k, l, &
                                           & eqn_idx%species%beg + i - 1))/d${XYZ}$(${SV}$)
                                end do
                            #:endif
                            p_rate(j, k, l) = p_rate(j, k, l) + f_pressure_rate(q_prim_vf, j, k, l, e_rate, y_rate)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_heat

    !> The pressure transport rate of given energy and species rates (rate_vf at eqn_idx%E and the species), such as the
    !! super-time-stepped diffusion's (diff_sts)
    subroutine s_projection_rates(q_prim_vf, rate_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_prim_vf, rate_vf
        real(wp)                                            :: e_rate
        real(wp), dimension(num_species)                    :: y_rate
        integer                                             :: i, j, k, l

        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, e_rate, y_rate]')
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    e_rate = real(rate_vf(eqn_idx%E)%sf(j, k, l), wp)
                    y_rate = 0._wp
                    #:if chemistry
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, num_species
                            y_rate(i) = real(rate_vf(eqn_idx%species%beg + i - 1)%sf(j, k, l), wp)
                        end do
                    #:endif
                    p_rate(j, k, l) = p_rate(j, k, l) + f_pressure_rate(q_prim_vf, j, k, l, e_rate, y_rate)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_projection_rates

    #:if chemistry
        !> Ideal-gas mixture of partial densities rho_Y at pressure pres: density, mass fractions, gas constant, temperature and
        !! cv. The projection's Gamma and bulk modulus are cv/R and (1 + R/cv) p
        subroutine s_chem_mixture(rho_Y, pres, rho, Ys, R_mix, T, cv)

            $:GPU_ROUTINE(function_name='s_chem_mixture', parallelism='[seq]', cray_inline=True)

            real(wp), dimension(num_species), intent(in)  :: rho_Y
            real(wp), intent(in)                          :: pres
            real(wp), intent(out)                         :: rho, R_mix, T, cv
            real(wp), dimension(num_species), intent(out) :: Ys
            real(wp)                                      :: mol_weight
            integer                                       :: i

            rho = 0._wp
            $:GPU_LOOP(parallelism='[seq]')
            do i = 1, num_species
                Ys(i) = max(0._wp, rho_Y(i))
                rho = rho + Ys(i)
            end do
            rho = max(rho, sgm_eps)
            Ys = Ys/rho
            call get_mixture_molecular_weight(Ys, mol_weight)
            R_mix = gas_constant/mol_weight
            T = pres/(rho*R_mix)
            call get_mixture_specific_heat_cv_mass(T, Ys, cv)

        end subroutine s_chem_mixture
    #:endif

    !> Divergence of the face velocity in cell (j, k, l): the one operator the transport sources and the pressure equation share
    pure function f_div_u_face(j, k, l) result(div_u)

        $:GPU_ROUTINE(function_name='f_div_u_face', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: j, k, l
        real(wp)            :: div_u

        div_u = (u_face(j, k, l, 1) - u_face(j - 1, k, l, 1))/dx(j)
        if (num_dims > 1) div_u = div_u + (u_face(j, k, l, 2) - u_face(j, k - 1, l, 2))/dy(k)
        if (num_dims > 2) div_u = div_u + (u_face(j, k, l, 3) - u_face(j, k, l - 1, 3))/dz(l)

    end function f_div_u_face

    !> Six-equation mixture modulus of a cell at pressure pres
    function f_six_eqn_modulus(alpha_rho, alpha, pres) result(kmix)

        $:GPU_ROUTINE(function_name='f_six_eqn_modulus', parallelism='[seq]', cray_inline=True)

        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3), intent(in) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids), intent(in) :: alpha_rho, alpha
        #:endif
        real(wp), intent(in) :: pres
        real(wp)             :: kmix, kk, a, r
        integer              :: i

        kmix = 0._wp
        $:GPU_LOOP(parallelism='[seq]')
        do i = 1, num_fluids
            a = alpha(i); r = alpha_rho(i)
            call s_phase_bulk_modulus(pres, a, r, i, kk)
            if (proj_woods_modulus) then
                kmix = kmix + max(a, 0._wp)/max(kk, sgm_eps)
            else
                kmix = kmix + max(a, 0._wp)*kk
            end if
        end do
        if (proj_woods_modulus) kmix = 1._wp/max(kmix, sgm_eps)
        kmix = max(kmix, sgm_eps)

    end function f_six_eqn_modulus

    !> Capillary acceleration of the face between cells (j, k, l) and (j2, k2, l2), their centres dist apart
    pure function f_face_capillary(j, k, l, j2, k2, l2, dist, q_cons_vf) result(acc)

        $:GPU_ROUTINE(function_name='f_face_capillary', parallelism='[seq]', cray_inline=True)

        integer, intent(in)                                 :: j, k, l, j2, k2, l2
        real(wp), intent(in)                                :: dist
        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp)                                            :: acc

        acc = f_capillary_accel(curv(j, k, l, 1), curv(j2, k2, l2, 1), curv(j, k, l, 2), curv(j2, k2, l2, 2), &
                                & real(q_cons_vf(eqn_idx%adv%beg)%sf(j, k, l), wp), real(q_cons_vf(eqn_idx%adv%beg)%sf(j2, k2, &
                                & l2), wp), rhostar(j, k, l), rhostar(j2, k2, l2), dist)

    end function f_face_capillary

    !> Interface normal component d at cell (j, k, l), from grad_alpha
    pure function f_interface_normal(d, j, k, l) result(n_d)

        $:GPU_ROUTINE(function_name='f_interface_normal', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: d, j, k, l
        real(wp)            :: n_d

        n_d = f_normal(grad_alpha(j, k, l, d), grad_alpha(j, k, l, 0))

    end function f_interface_normal

    !> Curvature kappa = -div(n) in the interface band, with n = grad(alpha_1)/|grad(alpha_1)|.
    subroutine s_compute_curvature(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp)                                            :: curv_c
        integer                                             :: j, k, l, adv_idx

        adv_idx = eqn_idx%adv%beg
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = ghost_bounds(3, 2)%beg, ghost_bounds(3, 2)%end
            do k = ghost_bounds(2, 2)%beg, ghost_bounds(2, 2)%end
                do j = ghost_bounds(1, 2)%beg, ghost_bounds(1, 2)%end
                    grad_alpha(j, k, l, 1) = real(q_cons_vf(adv_idx)%sf(j + 1, k, l) - q_cons_vf(adv_idx)%sf(j - 1, k, l), &
                               & wp)/(x_cc(j + 1) - x_cc(j - 1))
                    grad_alpha(j, k, l, 2) = 0._wp
                    grad_alpha(j, k, l, 3) = 0._wp
                    if (num_dims > 1) grad_alpha(j, k, l, 2) = real(q_cons_vf(adv_idx)%sf(j, k + 1, l) - q_cons_vf(adv_idx)%sf(j, &
                        & k - 1, l), wp)/(y_cc(k + 1) - y_cc(k - 1))
                    if (num_dims > 2) grad_alpha(j, k, l, 3) = real(q_cons_vf(adv_idx)%sf(j, k, l + 1) - q_cons_vf(adv_idx)%sf(j, &
                        & k, l - 1), wp)/(z_cc(l + 1) - z_cc(l - 1))
                    grad_alpha(j, k, l, 0) = sqrt(grad_alpha(j, k, l, 1)**2 + grad_alpha(j, k, l, 2)**2 + grad_alpha(j, k, l, 3)**2)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, curv_c]')
        do l = ghost_bounds(3, 1)%beg, ghost_bounds(3, 1)%end
            do k = ghost_bounds(2, 1)%beg, ghost_bounds(2, 1)%end
                do j = ghost_bounds(1, 1)%beg, ghost_bounds(1, 1)%end
                    curv(j, k, l, 1) = 0._wp
                    curv(j, k, l, 2) = 0._wp
                    if (grad_alpha(j, k, l, 0) > capillary_cutoff) then
                        curv_c = -(f_interface_normal(1, j + 1, k, l) - f_interface_normal(1, j - 1, k, &
                                   & l))/(x_cc(j + 1) - x_cc(j - 1))
                        if (num_dims > 1) curv_c = curv_c - (f_interface_normal(2, j, k + 1, l) - f_interface_normal(2, j, k - 1, &
                            & l))/(y_cc(k + 1) - y_cc(k - 1))
                        if (num_dims > 2) curv_c = curv_c - (f_interface_normal(3, j, k, l + 1) - f_interface_normal(3, j, k, &
                            & l - 1))/(z_cc(l + 1) - z_cc(l - 1))
                        curv(j, k, l, 1) = curv_c
                        curv(j, k, l, 2) = grad_alpha(j, k, l, 0)
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_compute_curvature

    !> Pressure solve and correction on the blended (star) state of one RK stage. With AMR the blocks go first, each with phase
    !! proj_phase_system, then the base grid, which solves the composite system, then each block with proj_phase_correct
    impure subroutine s_projection_apply(q_cons_vf, bc_type, pb_in, mv_in, q_T_sf, rkc, stage, phase)

        type(scalar_field), dimension(sys_size), intent(inout)                                     :: q_cons_vf
        type(integer_field), dimension(1:num_dims,1:2), intent(in)                                 :: bc_type
        real(stp), dimension(idwbuff(1)%beg:,idwbuff(2)%beg:,idwbuff(3)%beg:,1:,1:), intent(inout) :: pb_in, mv_in
        type(scalar_field), intent(inout)                                                          :: q_T_sf
        real(wp), dimension(4), intent(in)                                                         :: rkc
        integer, intent(in)                                                                        :: stage
        integer, intent(in), optional                                                              :: phase
        real(wp)                                                                                   :: tau
        real(wp), dimension(3)                                                                     :: accel
        logical                                                                                    :: do_system, do_correct

        tau = rkc(3)*dt/rkc(4)
        do_system = .true.
        do_correct = .true.
        if (present(phase)) then
            do_system = phase == proj_phase_system
            do_correct = phase == proj_phase_correct
        end if

        if (amr) call s_projection_frame(merge(amr_cur, 0, amr_in_fine_advance))
        call s_populate_variables_buffers(bc_type, q_cons_vf, pb_in, mv_in, q_T_sf)

        accel = 0._wp
        if (bodyForces) then
            call s_compute_acceleration(t_rhs)
            #:for D, XYZ in [(1, 'x'), (2, 'y'), (3, 'z')]
                if (bf_${XYZ}$) accel(${D}$) = accel_bf(${D}$)
            #:endfor
        end if

        call s_star_fields(q_cons_vf)
        if (do_system) then
            call s_face_predictor(q_cons_vf, tau, accel)
            call s_assemble_pressure_system(q_cons_vf, tau, rkc, stage)
            call s_projection_conductances()
            ! A block's system waits for the base grid's solve; its star density sets its ghost shifts (s_block_shifts)
            if (block_frame) call s_mga_set_grid(cur_frame, p_diag, cond_x, cond_y, cond_z, p_sys_rhs, p_guess, rhostar)
        end if

        if (block_frame) then
            if (do_correct) call s_composite_pressure()
        else
            if (stage == 1) then
                proj_pcg_iters = 0
                proj_pcg_res = 0._wp
            end if
            call nvtxStartRange("PROJ-PCG")
            call s_pressure_solve(bc_type, accel)
            call nvtxEndRange
        end if

        if (do_correct) then
            ! Momentum moves before the correction so both sides of a rank seam upwind the same state
            if (proj_lag_corr == 2) call s_mass_lag(q_cons_vf, tau, .true.)
            call s_correct_faces(q_cons_vf, tau, accel)
            if (proj_lag_corr > 0) call s_mass_lag(q_cons_vf, tau, .false.)
            call s_rebuild_energy(q_cons_vf, tau)
        end if

    end subroutine s_projection_apply

    !> Star density with its ghosts, and the curvature of the well-balanced surface tension
    subroutine s_star_fields(q_cons_vf)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        integer                                             :: i, j, k, l

        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l]')
        do l = idwbuff(3)%beg, idwbuff(3)%end
            do k = idwbuff(2)%beg, idwbuff(2)%end
                do j = idwbuff(1)%beg, idwbuff(1)%end
                    rhostar(j, k, l) = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = 1, num_fluids
                        rhostar(j, k, l) = rhostar(j, k, l) + real(q_cons_vf(i)%sf(j, k, l), wp)
                    end do
                    rhostar(j, k, l) = max(rhostar(j, k, l), sgm_eps)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        if (well_balanced_st) call s_compute_curvature(q_cons_vf)

    end subroutine s_star_fields

    !> The face predictor u_face from the star cell velocities, keeping the transport velocity in u0_face
    subroutine s_face_predictor(q_cons_vf, tau, accel)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), intent(in)                                :: tau
        real(wp), dimension(3), intent(in)                  :: accel
        real(wp)                                            :: dvel_bf
        integer                                             :: i, j, k, l, mom_idx, bc_code

        ! Keep the face velocity this stage was transported with, for s_mass_lag

        if (proj_lag_corr > 0) then
            $:GPU_PARALLEL_LOOP(collapse=4, private='[i, j, k, l]')
            do i = 1, num_dims
                do l = idwbuff(3)%beg, idwbuff(3)%end
                    do k = idwbuff(2)%beg, idwbuff(2)%end
                        do j = idwbuff(1)%beg, idwbuff(1)%end
                            u0_face(j, k, l, i) = u_face(j, k, l, i)
                        end do
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if

        ! Body forces and well-balanced surface tension enter on faces, where they meet the pressure gradient that balances them.
        ! A Dirichlet face keeps its prescribed velocity and the normal velocity vanishes on walls
        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                dvel_bf = tau*accel(${NORM_DIR}$)
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, bc_code]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            bc_code = f_face_bc(${NORM_DIR}$, j, k, l)
                            if (f_wall_face(bc_code)) then
                                u_face(j, k, l, ${NORM_DIR}$) = 0._wp
                            else if (bc_code /= BC_DIRICHLET) then
                                u_face(j, k, l, ${NORM_DIR}$) = 0.5_wp*(real(q_cons_vf(mom_idx)%sf(j, k, l), wp)/rhostar(j, k, &
                                       & l) + real(q_cons_vf(mom_idx)%sf(${SF(' + 1')}$), wp)/rhostar(${SF(' + 1')}$)) + dvel_bf
                                if (well_balanced_st) u_face(j, k, l, ${NORM_DIR}$) = u_face(j, k, l, &
                                    & ${NORM_DIR}$) + tau*f_face_capillary(j, k, l, ${SF(' + 1')}$, &
                                    & 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), q_cons_vf)
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor
        if (ib) call s_ib_faces()
        if (amr) call s_sync_edge_faces(0._wp)

    end subroutine s_face_predictor

    !> Diagonal p_diag, right-hand side p_sys_rhs and initial guess p_guess of the stage's pressure system
    subroutine s_assemble_pressure_system(q_cons_vf, tau, rkc, stage)

        type(scalar_field), dimension(sys_size), intent(in) :: q_cons_vf
        real(wp), intent(in)                                :: tau
        real(wp), dimension(4), intent(in)                  :: rkc
        integer, intent(in)                                 :: stage
        real(wp)                                            :: rho, gamma, pi_inf, qv, rho_c2, div_u, vol, ps

        #:if chemistry
            real(wp), dimension(num_species) :: rho_Y, Ys
            real(wp)                         :: R_mix, T, cv
        #:endif
        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids) :: alpha_rho, alpha
        #:endif
        integer :: i, j, k, l

        ! SPD system D_c p + sum_f K_f (p - p_nb) = b, the Helmholtz row scaled by V_c/(rho c^2 tau^2)
        #:if chemistry
            $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, rho, rho_c2, div_u, vol, ps, rho_Y, Ys, R_mix, T, cv]', &
                                & copyin='[rkc]')
        #:else
            $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, rho, gamma, pi_inf, qv, rho_c2, div_u, vol, alpha_rho, alpha, &
                                & ps]', copyin='[rkc]')
        #:endif
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    if (stage == 1) p_step0(j, k, l) = p_stage(j, k, l)
                    #:if chemistry
                        ! The frozen ideal-gas modulus of the mixture
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, num_species
                            rho_Y(i) = real(q_cons_vf(eqn_idx%species%beg + i - 1)%sf(j, k, l), wp)
                        end do
                        ps = p_stage(j, k, l)
                        call s_chem_mixture(rho_Y, ps, rho, Ys, R_mix, T, cv)
                        rho_c2 = max((1._wp + R_mix/cv)*ps, sgm_eps)
                    #:else
                        call s_compute_species_fraction(q_cons_vf, j, k, l, alpha_rho, alpha)
                        call s_compute_mixture_coefficients(alpha_rho, alpha, rho, gamma, pi_inf, qv)
                        if (model_eqns == model_eqns_6eq) then
                            ps = p_stage(j, k, l)
                            rho_c2 = f_six_eqn_modulus(alpha_rho, alpha, ps)
                        else
                            rho_c2 = max(f_bulk_modulus(p_stage(j, k, l), gamma, pi_inf), sgm_eps)
                        end if
                    #:endif
                    div_u = f_div_u_face(j, k, l)
                    vol = dx(j)
                    if (num_dims > 1) vol = vol*dy(k)
                    if (num_dims > 2) vol = vol*dz(l)
                    p_diag(j, k, l) = vol/(rho_c2*tau*tau)
                    p_sys_rhs(j, k, l) = p_diag(j, k, l)*((rkc(1)*p_stage(j, k, l) + rkc(2)*p_step0(j, k, &
                              & l) + rkc(3)*dt*p_rate(j, k, l))/rkc(4) - rho_c2*tau*div_u)
                    p_guess(j, k, l) = p_stage(j, k, l)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_assemble_pressure_system

    !> Correct u_face and the cell momenta by the solved pressure
    subroutine s_correct_faces(q_cons_vf, tau, accel)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: tau
        real(wp), dimension(3), intent(in)                     :: accel
        real(wp)                                               :: dvel_bf, dvel_p
        integer                                                :: j, k, l, mom_idx, bc_code

        ! Face correction with the operator's own conductance (area 1), so div(u_face) matches the solved pressure exactly. Cells
        ! take the mean of their faces' net acceleration (body force less pressure gradient, zero on walls): a hydrostatic balance
        ! on the faces then leaves the cells at rest too, and for uniform density this is the centered pressure gradient

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                mom_idx = eqn_idx%mom%beg + ${NORM_DIR - 1}$
                dvel_bf = tau*accel(${NORM_DIR}$)
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, dvel_p, bc_code]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            dvel_p = f_open_face(j, k, l, ${SF(' + 1')}$)*f_face_dvel_p(rhostar(j, k, l), &
                                                 & rhostar(${SF(' + 1')}$), 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), &
                                                 & real(p_solved(j, k, l), wp), real(p_solved(${SF(' + 1')}$), wp), tau)
                            u_face(j, k, l, ${NORM_DIR}$) = u_face(j, k, l, ${NORM_DIR}$) - dvel_p
                            face_flux(j, k, l) = dvel_bf - dvel_p
                            if (well_balanced_st) face_flux(j, k, l) = face_flux(j, k, l) + tau*f_face_capillary(j, k, l, &
                                & ${SF(' + 1')}$, 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), q_cons_vf)
                            bc_code = f_face_bc(${NORM_DIR}$, j, k, l)
                            if (f_wall_face(bc_code)) u_face(j, k, l, ${NORM_DIR}$) = 0._wp
                            if (f_wall_face(bc_code) .or. bc_code == BC_DIRICHLET) face_flux(j, k, l) = 0._wp
                            face_flux(j, k, l) = face_flux(j, k, l)*f_open_face(j, k, l, ${SF(' + 1')}$)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()

                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                do l = 0, p
                    do k = 0, n
                        do j = 0, m
                            q_cons_vf(mom_idx)%sf(j, k, l) = real(real(q_cons_vf(mom_idx)%sf(j, k, l), wp) + rhostar(j, k, &
                                      & l)*0.5_wp*(face_flux(${SF(' - 1')}$) + face_flux(j, k, l)), stp)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor
        if (ib) call s_ib_faces()
        if (amr) call s_sync_edge_faces(tau)

    end subroutine s_correct_faces

    !> Total energy from the solved pressure and the corrected state
    subroutine s_rebuild_energy(q_cons_vf, tau)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: tau
        real(wp)                                               :: rho, gamma, pi_inf, qv, dyn_pres
        real(wp)                                               :: ps, kmix, k_ph, tdiv, p_ph, e_ph, e_tot, a1, r1

        #:if chemistry
            real(wp), dimension(num_species) :: rho_Y, Ys
            real(wp)                         :: R_mix, T, cv, e_mix
        #:endif
        #:if not MFC_CASE_OPTIMIZATION and FIXED_BOUNDS
            real(wp), dimension(3) :: alpha_rho, alpha
        #:else
            real(wp), dimension(num_fluids) :: alpha_rho, alpha
        #:endif
        integer :: i, j, k, l

        #:if chemistry
            $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, rho, dyn_pres, rho_Y, Ys, R_mix, T, cv, e_mix]')
        #:else
            $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, rho, gamma, pi_inf, qv, dyn_pres, alpha_rho, alpha, ps, kmix, &
                                & k_ph, tdiv, p_ph, e_ph, e_tot, a1, r1]', firstprivate='[tau]')
        #:endif
        do l = 0, p
            do k = 0, n
                do j = 0, m
                    #:if chemistry
                        ! The ideal-gas mixture at the solved pressure: T = p/(rho R), then e(T, Y), with no Newton solve
                        $:GPU_LOOP(parallelism='[seq]')
                        do i = 1, num_species
                            rho_Y(i) = real(q_cons_vf(eqn_idx%species%beg + i - 1)%sf(j, k, l), wp)
                        end do
                        call s_chem_mixture(rho_Y, real(p_solved(j, k, l), wp), rho, Ys, R_mix, T, cv)
                        call get_mixture_energy_mass(T, Ys, e_mix)
                    #:else
                        call s_compute_species_fraction(q_cons_vf, j, k, l, alpha_rho, alpha)
                        call s_compute_mixture_coefficients(alpha_rho, alpha, rho, gamma, pi_inf, qv)
                    #:endif
                    dyn_pres = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do i = eqn_idx%mom%beg, eqn_idx%mom%end
                        dyn_pres = dyn_pres + 0.5_wp*real(q_cons_vf(i)%sf(j, k, l), wp)*(real(q_cons_vf(i)%sf(j, k, l), wp)/rho)
                    end do
                    #:if chemistry
                        q_cons_vf(eqn_idx%E)%sf(j, k, l) = real(rho*e_mix + dyn_pres, stp)
                    #:else
                        if (model_eqns == model_eqns_6eq) then
                            ps = p_stage(j, k, l)
                            kmix = f_six_eqn_modulus(alpha_rho, alpha, ps)
                            tdiv = tau*f_div_u_face(j, k, l)
                            e_tot = dyn_pres
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_fluids
                                a1 = alpha(i); r1 = alpha_rho(i)
                                call s_phase_bulk_modulus(ps, a1, r1, i, k_ph)
                                p_ph = real(p_solved(j, k, l), wp) + (kmix - k_ph)*tdiv
                                call s_phase_internal_energy(p_ph, a1, r1, i, e_ph)
                                q_cons_vf(eqn_idx%int_en%beg + i - 1)%sf(j, k, l) = real(e_ph, stp)
                                e_tot = e_tot + e_ph
                            end do
                            q_cons_vf(eqn_idx%E)%sf(j, k, l) = real(e_tot, stp)
                        else
                            q_cons_vf(eqn_idx%E)%sf(j, k, l) = real(gamma*real(p_solved(j, k, l), wp) + pi_inf + qv + dyn_pres, stp)
                        end if
                    #:endif
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_rebuild_energy

    !> Move the densities and alpha, or the momentum (mom), by the correction u_face - u0_face; uses p_rate as scratch
    subroutine s_mass_lag(q_cons_vf, tau, mom)

        type(scalar_field), dimension(sys_size), intent(inout) :: q_cons_vf
        real(wp), intent(in)                                   :: tau
        logical, intent(in)                                    :: mom
        real(wp)                                               :: lag_div_q, lag_div_u, du_face, u_f
        integer                                                :: lag_var, q_idx, j, k, l, n_alpha, n_spec, var_beg, var_end
        logical                                                :: amr_on

        ! A lone fluid's alpha is 1, which the difference leaves unchanged; a reacting mixture's species move with its density

        amr_on = amr
        if (amr) then
            frame_id = cur_frame
            frame_par = merge(mga_par(max(cur_frame, 1)), 0, block_frame)
            $:GPU_UPDATE(device='[frame_id, frame_par]')
        end if
        n_alpha = merge(0, num_fluids, num_fluids == 1)
        n_spec = merge(num_species, 0, chemistry)
        var_beg = merge(num_fluids + n_alpha + n_spec + 1, 1, mom)
        var_end = merge(num_fluids + n_alpha + n_spec + num_dims, num_fluids + n_alpha + n_spec, mom)
        do lag_var = var_beg, var_end
            if (lag_var <= num_fluids) then
                q_idx = lag_var
            else if (lag_var <= num_fluids + n_alpha) then
                q_idx = eqn_idx%adv%beg + lag_var - num_fluids - 1
            else if (lag_var <= num_fluids + n_alpha + n_spec) then
                q_idx = eqn_idx%species%beg + lag_var - num_fluids - n_alpha - 1
            else
                q_idx = eqn_idx%mom%beg + lag_var - num_fluids - n_alpha - n_spec - 1
            end if
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, lag_div_q, lag_div_u, du_face, u_f]', &
                                & firstprivate='[q_idx, amr_on]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        lag_div_q = 0._wp
                        lag_div_u = 0._wp
                        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
                            #:set SV = STENCIL_VAR
                            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
                            if (num_dims >= ${NORM_DIR}$) then
                                ! High face: between this cell and the next
                                u_f = u_face(j, k, l, ${NORM_DIR}$)
                                ! The correction
                                if (mom) u_f = u_f - f_open_face(j, k, l, ${SF(' + 1')}$)*f_face_dvel_p(rhostar(j, k, l), &
                                    & rhostar(${SF(' + 1')}$), &
                                    & 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)), real(p_solved(j, k, l), wp), &
                                    & real(p_solved(${SF(' + 1')}$), wp), tau)
                                if (f_wall_face(f_face_bc(${NORM_DIR}$, j, k, l))) u_f = 0._wp
                                du_face = u_f - u0_face(j, k, l, ${NORM_DIR}$)
                                if (amr_on) then
                                    if (f_edge_face(${NORM_DIR}$, j, k, l)) du_face = 0._wp
                                end if
                                lag_div_q = lag_div_q + du_face*real(merge(q_cons_vf(q_idx)%sf(j, k, l), &
                                                                     & q_cons_vf(q_idx)%sf(${SF(' + 1')}$), u_f >= 0._wp), &
                                                                     & wp)/d${XYZ}$(${SV}$)
                                lag_div_u = lag_div_u + du_face/d${XYZ}$(${SV}$)
                                ! Low face: between the previous cell and this one
                                u_f = u_face(${SF(' - 1')}$, ${NORM_DIR}$)
                                if (mom) u_f = u_f - f_open_face(${SF(' - 1')}$, j, k, l)*f_face_dvel_p(rhostar(${SF(' - 1')}$), &
                                    & rhostar(j, k, l), &
                                    & 0.5_wp*(d${XYZ}$(${SV}$ - 1) + d${XYZ}$(${SV}$)), real(p_solved(${SF(' - 1')}$), wp), &
                                    & real(p_solved(j, k, l), wp), tau)
                                if (f_wall_face(f_face_bc(${NORM_DIR}$, ${SF(' - 1')}$))) u_f = 0._wp
                                du_face = u_f - u0_face(${SF(' - 1')}$, ${NORM_DIR}$)
                                if (amr_on) then
                                    if (f_edge_face(${NORM_DIR}$, ${SF(' - 1')}$)) du_face = 0._wp
                                end if
                                lag_div_q = lag_div_q - du_face*real(merge(q_cons_vf(q_idx)%sf(${SF(' - 1')}$), &
                                                                     & q_cons_vf(q_idx)%sf(j, k, l), u_f >= 0._wp), &
                                                                     & wp)/d${XYZ}$(${SV}$)
                                lag_div_u = lag_div_u - du_face/d${XYZ}$(${SV}$)
                            end if
                        #:endfor
                        if (lag_var > num_fluids .and. lag_var <= num_fluids + n_alpha) lag_div_q = lag_div_q &
                            & - real(q_cons_vf(q_idx)%sf(j, k, l), wp)*lag_div_u
                        p_rate(j, k, l) = lag_div_q
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()

            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', firstprivate='[q_idx]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        q_cons_vf(q_idx)%sf(j, k, l) = real(real(q_cons_vf(q_idx)%sf(j, k, l), wp) - tau*p_rate(j, k, l), stp)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end subroutine s_mass_lag

    !> Face conductances of the pressure operator, with the operator's own face density (f_cond). A boundary face carries one only
    !! where it couples to something: a rank or periodic seam, or a pressure outlet's ghost at pres_out; elsewhere it is a wall
    subroutine s_projection_conductances()

        integer  :: j, k, l
        real(wp) :: area
        logical  :: coupled

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS, LAST in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l', 'm'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l', 'n'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k', 'p')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (num_dims >= ${NORM_DIR}$) then
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, area, coupled]')
                do l = face_bounds(3, ${NORM_DIR}$)%beg, face_bounds(3, ${NORM_DIR}$)%end
                    do k = face_bounds(2, ${NORM_DIR}$)%beg, face_bounds(2, ${NORM_DIR}$)%end
                        do j = face_bounds(1, ${NORM_DIR}$)%beg, face_bounds(1, ${NORM_DIR}$)%end
                            coupled = .true.
                            if (${SV}$ == -1) coupled = seam_lo(${NORM_DIR}$) .or. (has_pres_out(${NORM_DIR}$) &
                                & .and. bc_face_${XYZ}$(${BC_COORDS}$, 1) == BC_GHOST_EXTRAP)
                            if (${SV}$ == ${LAST}$) coupled = seam_hi(${NORM_DIR}$) .or. (has_pres_out(${NORM_DIR}$) &
                                & .and. bc_face_${XYZ}$(${BC_COORDS}$, 2) == BC_GHOST_EXTRAP)
                            cond_${XYZ}$(j, k, l) = 0._wp
                            if (coupled .and. f_open_face(j, k, l, ${SF(' + 1')}$) > 0.5_wp) then
                                #:if NORM_DIR == 1
                                    area = 1._wp
                                    if (num_dims > 1) area = dy(k)
                                    if (num_dims > 2) area = area*dz(l)
                                #:elif NORM_DIR == 2
                                    area = dx(j)
                                    if (num_dims > 2) area = area*dz(l)
                                #:else
                                    area = dx(j)*dy(k)
                                #:endif
                                cond_${XYZ}$(j, k, l) = f_cond(rhostar(j, k, l), rhostar(${SF(' + 1')}$), area, &
                                             & 0.5_wp*(d${XYZ}$(${SV}$) + d${XYZ}$(${SV}$ + 1)))
                            end if
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end if
        #:endfor

    end subroutine s_projection_conductances

    !> Solve the pressure system for p_solved, with filled ghosts, from the initial guess in p_guess; with AMR, the composite
    !! system of the base grid and the blocks, whose own systems they have handed to m_multigrid_amr
    impure subroutine s_pressure_solve(bc_type, accel)

        type(integer_field), dimension(1:num_dims,1:2), intent(in) :: bc_type
        real(wp), dimension(3), intent(in)                         :: accel  !< body-force acceleration
        real(wp)                                                   :: res
        integer                                                    :: iters, j, k, l

        call nvtxStartRange("PROJ-MG-BUILD")
        call s_mg_set_operator(p_diag, cond_x, cond_y, cond_z)
        call nvtxEndRange
        if (any(has_pres_out)) call s_pout_rhs()
        if (amr) then
            call s_mga_set_grid(0, p_diag, cond_x, cond_y, cond_z, p_sys_rhs, p_guess, rhostar)
            call s_block_shifts(accel)
            call s_mga_solve(iters, res)
            call s_composite_pressure()
        else
            call s_mg_solve(p_sys_rhs, p_guess, iters, res)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
            do l = 0, p
                do k = 0, n
                    do j = 0, m
                        p_solved(j, k, l) = real(p_guess(j, k, l), stp)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end if
        proj_pcg_iters = proj_pcg_iters + iters
        proj_pcg_res = max(proj_pcg_res, res)
        call s_populate_scalar_buffers(bc_type, p_solved_sf)
        if (any(has_pres_out)) call s_pout_ghosts()

    end subroutine s_pressure_solve

    !> A pressure outlet's fixed ghost enters the right-hand side as its face's conductance times pres_out
    subroutine s_pout_rhs()

        integer :: j, k, l

        #:for NORM_DIR, XYZ, STENCIL_VAR, COORDS, BC_COORDS in &
                [(1, 'x', 'j', '{STENCIL_IDX}, k, l', 'k, l'), &
                 (2, 'y', 'k', 'j, {STENCIL_IDX}, l', 'j, l'), &
                 (3, 'z', 'l', 'j, k, {STENCIL_IDX}', 'j, k')]
            #:set SV = STENCIL_VAR
            #:set SF = lambda offs: COORDS.format(STENCIL_IDX = SV + offs)
            if (has_pres_out(${NORM_DIR}$)) then
                #:for S, IP, FACE in [(1, 'plane_first', ' - 1'), (2, 'plane_last', '')]
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                    do l = plane_bounds(3, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(3, ${NORM_DIR}$, ${IP}$)%end
                        do k = plane_bounds(2, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(2, ${NORM_DIR}$, ${IP}$)%end
                            do j = plane_bounds(1, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(1, ${NORM_DIR}$, ${IP}$)%end
                                if (bc_face_${XYZ}$(${BC_COORDS}$, ${S}$) == BC_GHOST_EXTRAP) then
                                    p_sys_rhs(j, k, l) = p_sys_rhs(j, k, l) + cond_${XYZ}$(${SF(FACE)}$)*pres_out(${NORM_DIR}$)
                                end if
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                #:endfor
            end if
        #:endfor

    end subroutine s_pout_rhs

    !> A pressure outlet's ghost holds pres_out, so the face correction pushes flow out against it
    subroutine s_pout_ghosts()

        integer :: j, k, l

        #:for NORM_DIR, XYZ, BC_COORDS in [(1, 'x', 'k, l'), (2, 'y', 'j, l'), (3, 'z', 'j, k')]
            if (has_pres_out(${NORM_DIR}$)) then
                #:for S, IP in [(1, 'plane_ghost_lo'), (2, 'plane_ghost_hi')]
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
                    do l = plane_bounds(3, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(3, ${NORM_DIR}$, ${IP}$)%end
                        do k = plane_bounds(2, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(2, ${NORM_DIR}$, ${IP}$)%end
                            do j = plane_bounds(1, ${NORM_DIR}$, ${IP}$)%beg, plane_bounds(1, ${NORM_DIR}$, ${IP}$)%end
                                if (bc_face_${XYZ}$(${BC_COORDS}$, ${S}$) == BC_GHOST_EXTRAP) p_solved(j, k, &
                                    & l) = real(pres_out(${NORM_DIR}$), stp)
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                #:endfor
            end if
        #:endfor

    end subroutine s_pout_ghosts

    !> Deallocates the projection's arrays and the multigrid
    impure subroutine s_finalize_projection_module()

        integer :: i

        $:GPU_EXIT_DATA(detach='[p_solved_sf(1)%sf]')
        $:GPU_EXIT_DATA(detach='[solid_sf(1)%sf]')
        @:DEALLOCATE(solid)
        @:DEALLOCATE(u_face, u0_face, divu_face, p_rate, p_stage, p_step0, face_flux, rhostar, p_diag, p_sys_rhs, p_guess)
        @:DEALLOCATE(cond_x, cond_y, cond_z, p_solved, curv, grad_alpha, bc_face_x, bc_face_y, bc_face_z)
        if (amr) then
            do i = 0, mga_max_blocks
                call s_frame_free(i)
            end do
            call s_finalize_multigrid_amr()
        end if
        call s_finalize_multigrid_module()

    end subroutine s_finalize_projection_module

end module m_projection
