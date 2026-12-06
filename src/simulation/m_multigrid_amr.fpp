!>
!! @file
!! @brief Contains module m_multigrid_amr

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief Composite pressure solve over the base grid (grid 0) and its AMR blocks (grids 1 on) at every level: one system, in which
!! a block's edge face carries the flux between a fine cell and a ghost that is another block's cell or interpolated from the
!! block's parent, and the parent's cell outside takes the sum of its fine faces' fluxes, so both levels see the same flux. That
!! coupling is not symmetric, so the solver is BiCGStab, preconditioned by a cycle that smooths the blocks level by level around
!! the base grid's multigrid cycle (m_multigrid). One rank
module m_multigrid_amr

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_multigrid_levels
    use m_multigrid_exchange
    use m_multigrid, only: s_mg_cycle, s_mg_zero

    implicit none

    private; public :: s_mga_set_grid, s_mga_solve, s_mga_block_cells, s_mga_block_geometry, s_finalize_multigrid_amr, mga_grid, mga_x, mga_h, &
        & mga_flux, mga_own, mga_rho, mga_lo, mga_last, mga_par, mga_lev, mga_org, mga_max_blocks

    integer, parameter :: mga_max_blocks = 256
    !> Slots of a grid's vectors: the diagonal; the face conductances of the composite operator (v_cond + d; cell j holds the face
    !! to j + 1, from j = -1), zero under and around a child block, and of the grid's own operator (v_pc + d), which the
    !! preconditioner smooths with; the cell weight (0 under a child); the right-hand side; the block's ghost shift; the solution;
    !! the BiCGStab vectors; the child blocks' edge fluxes (mga_flux + d, indexed as the conductances); the child block over each
    !! cell (mga_own); the density the ghost shifts are built from (mga_rho); the preconditioner's right-hand side (v_q)
    integer, parameter :: v_diag = 1, v_cond = 1, v_w = 5, v_b = 6, mga_h = 7, mga_x = 8, v_r = 9, v_rh = 10, v_p = 11, v_v = 12, &
        & v_t = 13, v_y = 14, v_z = 15, mga_flux = 15, mga_own = 19, mga_rho = 20, v_q = 21, v_pc = 21, num_vec = 24
    integer, parameter, dimension(3, 3)            :: unit = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
    type(mg_amr_grid), dimension(0:mga_max_blocks) :: mga_grid
    $:GPU_DECLARE(create='[mga_grid]')
    integer, dimension(3,0:mga_max_blocks) :: mga_last = -1  !< last cell index of each grid, per direction
    !> Per block: its parent's cell under its first cell (in the parent's own indices), its first cell's index among all cells of
    !! its level, its parent grid and its level
    integer, dimension(3, mga_max_blocks)  :: mga_lo = 0
    integer, dimension(3,0:mga_max_blocks) :: mga_org = 0
    integer, dimension(mga_max_blocks)     :: mga_par = 0
    integer, dimension(0:mga_max_blocks)   :: mga_lev = 0
    $:GPU_DECLARE(create='[mga_lo, mga_org]')
    integer                            :: num_blocks = 0, num_lev = 0
    integer, dimension(mga_max_blocks) :: ord = 0  !< the blocks, coarsest level first
    logical                            :: laid_out = .false.  !< the weights and the child maps match the blocks

contains

    !> Hand the current grid's system to the solve as grid g (0: the base grid; otherwise the entered block): diagonal d, face
    !! conductances (cx(j, k, l) couples cells j and j + 1, from j = -1), right-hand side b, initial guess x and the density the
    !! ghost shifts are built from (ghosts included)
    impure subroutine s_mga_set_grid(g, d, cx, cy, cz, b, x, rho)

        integer, intent(in)                        :: g
        real(wp), dimension(0:,0:,0:), intent(in)  :: d, b, x
        real(wp), dimension(-1:,0:,0:), intent(in) :: cx
        real(wp), dimension(0:,-1:,0:), intent(in) :: cy
        real(wp), dimension(0:,0:,-1:), intent(in) :: cz
        real(wp), dimension(idwbuff_alloc(1)%beg:,idwbuff_alloc(2)%beg:,idwbuff_alloc(3)%beg:), intent(in) :: rho
        integer                                    :: j, k, l, gy, gz, last(3)

        @:PROHIBIT(g > mga_max_blocks, "proj_method with amr: more blocks than mga_max_blocks")
        call s_mga_storage(g)
        if (g > 0) then
            call s_mga_block_geometry(g, mga_lev(g), mga_par(g), mga_lo(:,g), mga_org(:,g), last)
            $:GPU_UPDATE(device='[mga_lo, mga_org]')
        end if
        gy = merge(1, 0, n > 0)
        gz = merge(1, 0, p > 0)

        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = -gz, p + gz
            do k = -gy, n + gy
                do j = -1, m + 1
                    mga_grid(g)%v(j, k, l, mga_rho) = rho(j, k, l)
                    if (j <= m .and. k <= n .and. l <= p) then
                        if (k >= 0 .and. l >= 0) mga_grid(g)%v(j, k, l, v_pc + 1) = cx(j, k, l)
                        if (num_dims > 1 .and. j >= 0 .and. l >= 0) mga_grid(g)%v(j, k, l, v_pc + 2) = cy(j, k, l)
                        if (num_dims > 2 .and. j >= 0 .and. k >= 0) mga_grid(g)%v(j, k, l, v_pc + 3) = cz(j, k, l)
                        if (j >= 0 .and. k >= 0 .and. l >= 0) then
                            mga_grid(g)%v(j, k, l, v_diag) = d(j, k, l)
                            mga_grid(g)%v(j, k, l, v_b) = b(j, k, l)
                            mga_grid(g)%v(j, k, l, mga_x) = x(j, k, l)
                        end if
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_mga_set_grid

    !> Storage of grid g at the current grid's size
    impure subroutine s_mga_storage(g)

        integer, intent(in) :: g
        integer             :: gy, gz

        if (associated(mga_grid(g)%v)) then
            if (all(mga_last(:,g) == [m, n, p])) return
            @:DEALLOCATE(mga_grid(g)%v)
        end if
        mga_last(:,g) = [m, n, p]
        gy = merge(1, 0, n > 0)
        gz = merge(1, 0, p > 0)
        @:ALLOCATE(mga_grid(g)%v(-1:m + 1, -gy:n + gy, -gz:p + gz, 1:num_vec))
        @:ACC_SETUP_mg_amr_grid(mga_grid(g))
        mga_grid(g)%v = 0._wp
        $:GPU_UPDATE(device='[mga_grid(g)%v]')
        laid_out = .false.

    end subroutine s_mga_storage

    !> Block g from the AMR block list: its level, its parent grid (0: the base grid), its parent's cell under its first cell (in
    !! the parent's own indices), its first cell's index among all cells of its level, and its last cell index
    impure subroutine s_mga_block_geometry(g, lev, par, lo, org, last)

        integer, intent(in)  :: g
        integer, intent(out) :: lev, par, lo(3), org(3), last(3)
        integer              :: o, nd

        nd = num_dims
        lev = amr_block_level(g)
        par = 0
        lo = 0; org = 0; last = 0
        lo(1:nd) = amr_region_lo_all(1:nd,g)
        do o = 1, merge(amr_num_blocks, 0, lev > 1)
            if (amr_block_level(o) /= lev - 1) cycle
            if (any(amr_region_lo_all(1:nd,o) > amr_region_lo_all(1:nd,g)) .or. any(amr_region_hi_all(1:nd, &
                & o) < amr_region_hi_all(1:nd,g))) cycle
            par = o
            lo(1:nd) = amr_ref_ratio**(lev - 1)*(amr_region_lo_all(1:nd,g) - amr_region_lo_all(1:nd,o))
        end do
        @:PROHIBIT(lev > 1 .and. par == 0, "proj_method with amr: a nested block without a parent block")
        org(1:nd) = amr_ref_ratio**lev*amr_region_lo_all(1:nd,g)
        last(1:nd) = amr_ref_ratio**lev*(amr_region_hi_all(1:nd,g) - amr_region_lo_all(1:nd,g) + 1) - 1

    end subroutine s_mga_block_geometry

    !> Cells lo to hi of block g's parent under it, in the parent's own indices
    pure subroutine s_mga_block_cells(g, lo, hi)

        integer, intent(in)  :: g
        integer, intent(out) :: lo(3), hi(3)

        lo = mga_lo(:,g)
        hi = lo
        hi(1:num_dims) = lo(1:num_dims) + (mga_last(1:num_dims,g) + 1)/amr_ref_ratio - 1

    end subroutine s_mga_block_cells

    !> The blocks in level order, and on every grid the child block over each cell (ghosts included: a ghost inside a same-level
    !! block takes that block's map) and the cell weights, 0 under a child
    impure subroutine s_mga_layout()

        integer :: g, o, lev, i, j, k, l, nx, ny, nz, gy, gz, j0, j1, k0, k1, l0, l1, pg
        integer :: lo(3), hi(3)

        num_blocks = amr_num_blocks
        num_lev = 0
        o = 0
        do lev = 1, maxval(mga_lev(1:num_blocks))
            do g = 1, num_blocks
                @:PROHIBIT(mga_last(1, g) < 0, "proj_method with amr: a block without a system")
                if (mga_lev(g) /= lev) cycle
                o = o + 1
                ord(o) = g
                num_lev = lev
            end do
        end do

        do g = 0, num_blocks
            call s_mga_fill(g, mga_own, 0._wp)
        end do
        do i = 1, num_blocks
            g = ord(i)
            pg = mga_par(g)
            call s_mga_block_cells(g, lo, hi)
            j0 = lo(1); j1 = hi(1)
            k0 = lo(2); k1 = hi(2)
            l0 = lo(3); l1 = hi(3)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', firstprivate='[g, pg]')
            do l = l0, l1
                do k = k0, k1
                    do j = j0, j1
                        mga_grid(pg)%v(j, k, l, mga_own) = real(g, wp)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do
        ! Coarsest first: a block's ghosts read its parent's map, ghosts included
        do i = 1, num_blocks
            call s_mga_ghosts(ord(i), mga_own, .false., .true.)
        end do
        do g = 0, num_blocks
            nx = mga_last(1, g)
            ny = mga_last(2, g)
            nz = mga_last(3, g)
            gy = merge(1, 0, ny > 0)
            gz = merge(1, 0, nz > 0)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', firstprivate='[g]')
            do l = -gz, nz + gz
                do k = -gy, ny + gy
                    do j = -1, nx + 1
                        mga_grid(g)%v(j, k, l, v_w) = merge(0._wp, 1._wp, mga_grid(g)%v(j, k, l, mga_own) > 0.5_wp)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do
        laid_out = .true.

    end subroutine s_mga_layout

    !> The composite operator's conductances and right-hand side from each grid's own: a face under or around a child block
    !! carries no conductance, since the child's fluxes replace it, and a cell under a child is not solved
    impure subroutine s_mga_mask()

        integer  :: g, d, j, k, l, nx, ny, nz, gy, gz
        real(wp) :: w

        do g = 0, num_blocks
            nx = mga_last(1, g)
            ny = mga_last(2, g)
            nz = mga_last(3, g)
            gy = merge(1, 0, ny > 0)
            gz = merge(1, 0, nz > 0)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[d, j, k, l, w]', firstprivate='[g]')
            do l = -gz, nz
                do k = -gy, ny
                    do j = -1, nx
                        w = mga_grid(g)%v(j, k, l, v_w)
                        $:GPU_LOOP(parallelism='[seq]')
                        do d = 1, num_dims
                            mga_grid(g)%v(j, k, l, v_cond + d) = mga_grid(g)%v(j, k, l, v_pc + d)*w*mga_grid(g)%v(j + unit(1, d), &
                                     & k + unit(2, d), l + unit(3, d), v_w)
                        end do
                        if (j >= 0 .and. k >= 0 .and. l >= 0) mga_grid(g)%v(j, k, l, v_b) = w*mga_grid(g)%v(j, k, l, v_b)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end subroutine s_mga_mask

    !> Solve the composite system from the guess in slot mga_x, to proj_tol relative to the initial residual (or a round-off floor
    !! relative to b), at most proj_max_iters iterations. Leaves the solution in mga_x, with the blocks' ghosts and the cells under
    !! a block (the mean of its cells) filled, and each block's edge fluxes in its parent's mga_flux slots. Returns the iterations
    !! taken, each two preconditioner cycles, and the final residual relative to the initial one (0 for none)
    impure subroutine s_mga_solve(iters, res)

        integer, intent(out)  :: iters
        real(wp), intent(out) :: res
        real(wp)              :: bnorm, rnorm, rtol, r0, rho, rho_new, alpha, beta, omega
        integer               :: it

        iters = 0
        res = 0._wp
        if (.not. laid_out) call s_mga_layout()
        call s_mga_mask()
        call s_mga_apply(mga_x, v_r, .true.)
        call s_mga_comb(v_r, 1._wp, v_b, -1._wp, v_r)
        bnorm = sqrt(f_mga_dot(v_b, v_b))
        rnorm = sqrt(f_mga_dot(v_r, v_r))
        rtol = max(proj_tol*rnorm, mg_res_floor*bnorm)
        r0 = rnorm

        if (rnorm > rtol) then
            call s_mga_comb(v_rh, 1._wp, v_r, 0._wp, v_r)
            call s_mga_comb(v_p, 0._wp, v_r, 0._wp, v_r)
            call s_mga_comb(v_v, 0._wp, v_r, 0._wp, v_r)
            rho = 1._wp
            alpha = 1._wp
            omega = 1._wp
            do it = 1, proj_max_iters
                rho_new = f_mga_dot(v_rh, v_r)
                if (abs(rho_new) <= tiny(1._wp)) exit
                beta = (rho_new/rho)*(alpha/omega)
                rho = rho_new
                call s_mga_comb(v_p, beta, v_p, -beta*omega, v_v)
                call s_mga_comb(v_p, 1._wp, v_p, 1._wp, v_r)
                call s_mga_precond(v_p, v_y)
                call s_mga_apply(v_y, v_v, .false.)
                alpha = rho/f_mga_dot(v_rh, v_v)
                call s_mga_comb(mga_x, 1._wp, mga_x, alpha, v_y)
                call s_mga_comb(v_r, 1._wp, v_r, -alpha, v_v)
                iters = iters + 1
                rnorm = sqrt(f_mga_dot(v_r, v_r))
                if (rnorm <= rtol) exit
                call s_mga_precond(v_r, v_z)
                call s_mga_apply(v_z, v_t, .false.)
                omega = f_mga_dot(v_t, v_r)/f_mga_dot(v_t, v_t)
                call s_mga_comb(mga_x, 1._wp, mga_x, omega, v_z)
                call s_mga_comb(v_r, 1._wp, v_r, -omega, v_t)
                rnorm = sqrt(f_mga_dot(v_r, v_r))
                if (rnorm <= rtol) exit
            end do
            res = rnorm/r0
        end if
        call s_mga_couple(mga_x, .true.)

    end subroutine s_mga_solve

    !> Couple the grids for the vector in slot iv: the cells under a block take the mean of its cells (finest first), the blocks'
    !! ghosts the cells of a block they lie in or else their interpolant of the parent (coarsest first; shifted if affine), and
    !! each parent's mga_flux slots its blocks' edge fluxes
    impure subroutine s_mga_couple(iv, affine)

        integer, intent(in) :: iv
        logical, intent(in) :: affine
        integer             :: i

        do i = num_blocks, 1, -1
            call s_mga_restrict(ord(i), iv)
        end do
        do i = 1, num_blocks
            call s_mga_ghosts(ord(i), iv, affine, .false.)
        end do
        call s_mga_edge_flux(iv, 0)

    end subroutine s_mga_couple

    !> Slot iy = A applied to slot ix. affine adds the blocks' ghost shifts, so that b less the result is the system's residual
    impure subroutine s_mga_apply(ix, iy, affine)

        integer, intent(in) :: ix, iy
        logical, intent(in) :: affine
        integer             :: g, j, k, l, nx, ny, nz
        real(wp)            :: diag, nb_sum

        call s_mga_couple(ix, affine)
        call s_mg_exchange(1, mga_grid(0)%v(:,:,:,ix))
        do g = 0, num_blocks
            nx = mga_last(1, g)
            ny = mga_last(2, g)
            nz = mga_last(3, g)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, diag, nb_sum]', firstprivate='[g]')
            do l = 0, nz
                do k = 0, ny
                    do j = 0, nx
                        call s_mga_row(g, v_cond, ix, j, k, l, diag, nb_sum)
                        mga_grid(g)%v(j, k, l, iy) = mga_grid(g)%v(j, k, l, v_w)*(diag*mga_grid(g)%v(j, k, l, &
                                 & ix) - nb_sum + f_edge_div(g, j, k, l))
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end subroutine s_mga_apply

    !> Row of grid g's operator with the conductances in slots ic + d, at cell (j, k, l), for the vector in slot iv: diagonal and
    !! conductance-weighted neighbor sum
    pure subroutine s_mga_row(g, ic, iv, j, k, l, diag, nb_sum)

        $:GPU_ROUTINE(function_name='s_mga_row', parallelism='[seq]', cray_inline=True)

        integer, intent(in)   :: g, ic, iv, j, k, l
        real(wp), intent(out) :: diag, nb_sum
        real(wp)              :: c_lo, c_hi
        integer               :: d

        diag = mga_grid(g)%v(j, k, l, v_diag)
        nb_sum = 0._wp
        do d = 1, num_dims
            c_lo = mga_grid(g)%v(j - unit(1, d), k - unit(2, d), l - unit(3, d), ic + d)
            c_hi = mga_grid(g)%v(j, k, l, ic + d)
            diag = diag + c_lo + c_hi
            nb_sum = nb_sum + c_lo*mga_grid(g)%v(j - unit(1, d), k - unit(2, d), l - unit(3, d), &
                & iv) + c_hi*mga_grid(g)%v(j + unit(1, d), k + unit(2, d), l + unit(3, d), iv)
        end do

    end subroutine s_mga_row

    !> What its child blocks' edge fluxes add to grid g's row at cell (j, k, l): in through its low faces, out through its high
    pure function f_edge_div(g, j, k, l) result(div)

        $:GPU_ROUTINE(function_name='f_edge_div', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: g, j, k, l
        real(wp)            :: div
        integer             :: d

        div = 0._wp
        do d = 1, num_dims
            div = div + mga_grid(g)%v(j - unit(1, d), k - unit(2, d), l - unit(3, d), mga_flux + d) - mga_grid(g)%v(j, k, l, &
                & mga_flux + d)
        end do

    end function f_edge_div

    !> The cells of block g's parent under it take the mean of its cells, slot iv
    impure subroutine s_mga_restrict(g, iv)

        integer, intent(in) :: g, iv
        integer             :: j, k, l, a, b, c, ratio, kids, j0, j1, k0, k1, l0, l1, r1, r2, r3, pg
        integer             :: lo(3), hi(3), rr(3)
        real(wp)            :: total

        ratio = amr_ref_ratio
        kids = ratio**num_dims
        pg = mga_par(g)
        call s_mga_block_cells(g, lo, hi)
        rr = merge(ratio - 1, 0, [1, 2, 3] <= num_dims)
        j0 = lo(1); j1 = hi(1)
        k0 = lo(2); k1 = hi(2)
        l0 = lo(3); l1 = hi(3)
        r1 = rr(1); r2 = rr(2); r3 = rr(3)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, a, b, c, total]', firstprivate='[ratio, kids, g, pg]', copyin='[lo]')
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
                                total = total + mga_grid(g)%v(ratio*(j - lo(1)) + a, ratio*(k - lo(2)) + b, &
                                                              & ratio*(l - lo(3)) + c, iv)
                            end do
                        end do
                    end do
                    mga_grid(pg)%v(j, k, l, iv) = total/real(kids, wp)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_mga_restrict

    !> Block g's ghosts of slot iv. A ghost inside another block of its level takes that block's cell. Any other, unless
    !! siblings_only, is interpolated from the parent: its centre lies off = (i + 1/2)/r - 1/2 parent cells from its parent
    !! cell's along each direction (locally uniform spacing), and it takes the parent's values interpolated linearly toward the
    !! next parent cell on that side, plus the block's shift (mga_h) if affine
    impure subroutine s_mga_ghosts(g, iv, affine, siblings_only)

        integer, intent(in) :: g, iv
        logical, intent(in) :: affine, siblings_only
        integer             :: j, k, l, i, ratio, nx, ny, nz, gy, gz, side, own, pg
        integer             :: lo(3), cell(3), idx(3), fi(3)
        real(wp)            :: off, val, val_c, shift

        ratio = amr_ref_ratio
        pg = mga_par(g)
        lo = mga_lo(:,g)
        nx = mga_last(1, g)
        ny = mga_last(2, g)
        nz = mga_last(3, g)
        gy = merge(1, 0, ny > 0)
        gz = merge(1, 0, nz > 0)
        shift = merge(1._wp, 0._wp, affine)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, cell, idx, fi, off, val, val_c, side, own]', &
                            & firstprivate='[ratio, shift, siblings_only, g, pg]', copyin='[lo]')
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
                        own = nint(mga_grid(pg)%v(cell(1), cell(2), cell(3), mga_own))
                        if (own > 0) then
                            fi = 0
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_dims
                                fi(i) = mga_org(i, g) + idx(i) - mga_org(i, own)
                            end do
                            mga_grid(g)%v(j, k, l, iv) = mga_grid(own)%v(fi(1), fi(2), fi(3), iv)
                        else if (.not. siblings_only) then
                            val_c = mga_grid(pg)%v(cell(1), cell(2), cell(3), iv)
                            val = val_c
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_dims
                                off = (real(modulo(idx(i), ratio), wp) + 0.5_wp)/real(ratio, wp) - 0.5_wp
                                side = merge(1, -1, off > 0._wp)
                                val = val + abs(off)*(mga_grid(pg)%v(cell(1) + side*unit(1, i), cell(2) + side*unit(2, i), &
                                    & cell(3) + side*unit(3, i), iv) - val_c)
                            end do
                            mga_grid(g)%v(j, k, l, iv) = val + shift*mga_grid(g)%v(j, k, l, mga_h)
                        end if
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_mga_ghosts

    !> The mga_flux slots of the parents of the blocks of level lev (every level if 0): on each parent face along a block's edge,
    !! the sum over its fine faces of the conductance times the difference of slot iv across the face (high less low), with the
    !! blocks' ghosts as they stand
    impure subroutine s_mga_edge_flux(iv, lev)

        integer, intent(in) :: iv, lev
        integer             :: g, d, side, j, k, l, a, b, c, ratio, fine_face, j0, j1, k0, k1, l0, l1, r1, r2, r3, pg
        integer             :: lo(3), hi(3), flo(3), fhi(3), rr(3), fi(3)
        real(wp)            :: total

        ratio = amr_ref_ratio
        do g = 1, num_blocks
            if (lev > 0 .and. mga_lev(g) /= lev) cycle
            pg = mga_par(g)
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
                    $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, a, b, c, fi, total]', firstprivate='[ratio, fine_face, &
                                        & d, g, pg]', copyin='[lo]')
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
                                            total = total + mga_grid(g)%v(fi(1), fi(2), fi(3), &
                                                                          & v_cond + d)*(mga_grid(g)%v(fi(1) + unit(1, d), &
                                                                          & fi(2) + unit(2, d), fi(3) + unit(3, d), &
                                                                          & iv) - mga_grid(g)%v(fi(1), fi(2), fi(3), iv))
                                        end do
                                    end do
                                end do
                                mga_grid(pg)%v(j, k, l, mga_flux + d) = total
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end do
            end do
        end do

    end subroutine s_mga_edge_flux

    !> Preconditioner, slot ir into slot iz. From the finest level down: smooth a level's blocks with zero ghosts, then give each
    !! parent the residual it is left with (under a block, the sum of the block's, its ghosts in other blocks now filled). The
    !! base grid runs its multigrid cycle. Then up: add the parent's correction to each block and smooth it again against the
    !! parent and its neighbors
    impure subroutine s_mga_precond(ir, iz)

        integer, intent(in) :: ir, iz
        integer             :: g, i, s, lev, j, k, l, nx, ny, nz, ratio, pg
        integer             :: lo(3)

        ratio = amr_ref_ratio
        call s_mga_comb(v_q, 1._wp, ir, 0._wp, ir)
        do lev = num_lev, 1, -1
            do i = 1, num_blocks
                g = ord(i)
                if (mga_lev(g) /= lev) cycle
                call s_mga_fill(g, iz, 0._wp)
                do s = 1, proj_mg_sweeps
                    call s_mga_smooth(g, iz, 0)
                    call s_mga_smooth(g, iz, 1)
                end do
            end do
            do g = 1, num_blocks
                if (mga_lev(g) == lev) call s_mga_ghosts(g, iz, .false., .true.)
            end do
            call s_mga_edge_flux(iz, lev)
            do g = 0, num_blocks
                if (mga_lev(g) == lev - 1) call s_mga_edge_rhs(g)
            end do
            do g = 1, num_blocks
                if (mga_lev(g) == lev) call s_mga_gather(g, iz)
            end do
        end do

        call s_mg_zero(1, mg_lev(1)%corr)
        call s_mg_cycle(1)
        nx = mga_last(1, 0)
        ny = mga_last(2, 0)
        nz = mga_last(3, 0)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = 0, nz
            do k = 0, ny
                do j = 0, nx
                    mga_grid(0)%v(j, k, l, iz) = mg_lev(1)%corr(j, k, l)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

        do lev = 1, num_lev
            do g = 1, num_blocks
                if (mga_lev(g) /= lev) cycle
                pg = mga_par(g)
                lo = mga_lo(:,g)
                nx = mga_last(1, g)
                ny = mga_last(2, g)
                nz = mga_last(3, g)
                $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', firstprivate='[ratio, g, pg]', copyin='[lo]')
                do l = 0, nz
                    do k = 0, ny
                        do j = 0, nx
                            mga_grid(g)%v(j, k, l, iz) = mga_grid(g)%v(j, k, l, iz) + mga_grid(pg)%v(lo(1) + j/ratio, &
                                     & lo(2) + k/ratio, lo(3) + l/ratio, iz)
                        end do
                    end do
                end do
                $:END_GPU_PARALLEL_LOOP()
            end do
            do g = 1, num_blocks
                if (mga_lev(g) == lev) call s_mga_ghosts(g, iz, .false., .false.)
            end do
            do g = 1, num_blocks
                if (mga_lev(g) /= lev) cycle
                do s = 1, proj_mg_sweeps
                    call s_mga_smooth(g, iz, 1)
                    call s_mga_smooth(g, iz, 0)
                end do
            end do
        end do

    end subroutine s_mga_precond

    !> Take the child blocks' edge fluxes out of grid g's preconditioner right-hand side: slot v_q, or the base grid's multigrid
    !! right-hand side from its residual in slot v_q
    impure subroutine s_mga_edge_rhs(g)

        integer, intent(in) :: g
        integer             :: j, k, l, nx, ny, nz

        nx = mga_last(1, g)
        ny = mga_last(2, g)
        nz = mga_last(3, g)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', firstprivate='[g]')
        do l = 0, nz
            do k = 0, ny
                do j = 0, nx
                    if (g == 0) then
                        mg_lev(1)%rhs(j, k, l) = mga_grid(g)%v(j, k, l, v_q) - f_edge_div(g, j, k, l)
                    else
                        mga_grid(g)%v(j, k, l, v_q) = mga_grid(g)%v(j, k, l, v_q) - f_edge_div(g, j, k, l)
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_mga_edge_rhs

    !> The preconditioner right-hand side of block g's parent under it: the sum of the block's residual, for its correction in
    !! slot iz
    impure subroutine s_mga_gather(g, iz)

        integer, intent(in) :: g, iz
        integer             :: j, k, l, a, b, c, ratio, j0, j1, k0, k1, l0, l1, r1, r2, r3, pg
        integer             :: lo(3), hi(3), rr(3)
        real(wp)            :: diag, nb_sum, total

        ratio = amr_ref_ratio
        pg = mga_par(g)
        rr = merge(ratio - 1, 0, [1, 2, 3] <= num_dims)
        call s_mga_block_cells(g, lo, hi)
        j0 = lo(1); j1 = hi(1)
        k0 = lo(2); k1 = hi(2)
        l0 = lo(3); l1 = hi(3)
        r1 = rr(1); r2 = rr(2); r3 = rr(3)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, a, b, c, diag, nb_sum, total]', firstprivate='[ratio, g, pg]')
        do l = l0, l1
            do k = k0, k1
                do j = j0, j1
                    total = 0._wp
                    $:GPU_LOOP(parallelism='[seq]')
                    do c = ratio*(l - l0), ratio*(l - l0) + r3
                        $:GPU_LOOP(parallelism='[seq]')
                        do b = ratio*(k - k0), ratio*(k - k0) + r2
                            $:GPU_LOOP(parallelism='[seq]')
                            do a = ratio*(j - j0), ratio*(j - j0) + r1
                                call s_mga_row(g, v_pc, iz, a, b, c, diag, nb_sum)
                                total = total + mga_grid(g)%v(a, b, c, v_q) - (diag*mga_grid(g)%v(a, b, c, iz) - nb_sum)
                            end do
                        end do
                    end do
                    if (pg == 0) then
                        mg_lev(1)%rhs(j, k, l) = total
                    else
                        mga_grid(pg)%v(j, k, l, v_q) = total
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_mga_gather

    !> One red-black Gauss-Seidel half-sweep of the given color on block g with its own operator: slot iz toward the solution for
    !! its preconditioner right-hand side
    impure subroutine s_mga_smooth(g, iz, color)

        integer, intent(in) :: g, iz, color
        integer             :: j, k, l, nx, ny, nz
        real(wp)            :: diag, nb_sum

        nx = mga_last(1, g)
        ny = mga_last(2, g)
        nz = mga_last(3, g)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, diag, nb_sum]', firstprivate='[g]')
        do l = 0, nz
            do k = 0, ny
                do j = 0, nx
                    if (mod(j + k + l, 2) == color) then
                        call s_mga_row(g, v_pc, iz, j, k, l, diag, nb_sum)
                        mga_grid(g)%v(j, k, l, iz) = (mga_grid(g)%v(j, k, l, v_q) + nb_sum)/diag
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_mga_smooth

    !> Slot iv of grid g = val, ghosts included
    impure subroutine s_mga_fill(g, iv, val)

        integer, intent(in)  :: g, iv
        real(wp), intent(in) :: val
        integer              :: j, k, l, gy, gz, nx, ny, nz

        gy = merge(1, 0, mga_last(2, g) > 0)
        gz = merge(1, 0, mga_last(3, g) > 0)
        nx = mga_last(1, g)
        ny = mga_last(2, g)
        nz = mga_last(3, g)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', firstprivate='[g, val]')
        do l = -gz, nz + gz
            do k = -gy, ny + gy
                do j = -1, nx + 1
                    mga_grid(g)%v(j, k, l, iv) = val
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_mga_fill

    !> Slot io = a*(slot ia) + b*(slot ib) over the cells of every grid
    impure subroutine s_mga_comb(io, a, ia, b, ib)

        integer, intent(in)  :: io, ia, ib
        real(wp), intent(in) :: a, b
        integer              :: g, j, k, l, nx, ny, nz

        do g = 0, num_blocks
            nx = mga_last(1, g)
            ny = mga_last(2, g)
            nz = mga_last(3, g)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', firstprivate='[g]')
            do l = 0, nz
                do k = 0, ny
                    do j = 0, nx
                        mga_grid(g)%v(j, k, l, io) = a*mga_grid(g)%v(j, k, l, ia) + b*mga_grid(g)%v(j, k, l, ib)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end subroutine s_mga_comb

    !> Inner product of slots ia and ib over the cells of every grid; a residual is zero in the cells under a block
    impure function f_mga_dot(ia, ib) result(res)

        integer, intent(in) :: ia, ib
        real(wp)            :: res, loc
        integer             :: g, j, k, l, nx, ny, nz

        res = 0._wp
        do g = 0, num_blocks
            loc = 0._wp
            nx = mga_last(1, g)
            ny = mga_last(2, g)
            nz = mga_last(3, g)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', firstprivate='[g]', reduction='[[loc]]', reductionOp='[+]')
            do l = 0, nz
                do k = 0, ny
                    do j = 0, nx
                        loc = loc + mga_grid(g)%v(j, k, l, ia)*mga_grid(g)%v(j, k, l, ib)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
            res = res + loc
        end do

    end function f_mga_dot

    !> Release every grid; the next s_mga_set_grid of each rebuilds it (also after a regrid)
    impure subroutine s_finalize_multigrid_amr()

        integer :: g

        do g = 0, mga_max_blocks
            if (associated(mga_grid(g)%v)) then
                @:DEALLOCATE(mga_grid(g)%v)
            end if
        end do
        mga_last = -1
        mga_par = 0
        mga_lev = 0
        laid_out = .false.

    end subroutine s_finalize_multigrid_amr

end module m_multigrid_amr
