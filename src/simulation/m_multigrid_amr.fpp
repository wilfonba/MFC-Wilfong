!>
!! @file
!! @brief Contains module m_multigrid_amr

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief Composite pressure solve over the base grid (grid 0) and its AMR blocks (grids 1 on): one system, in which a block's edge
!! face carries the flux between a fine cell and a ghost interpolated from the base grid, and the base cell outside takes the sum
!! of its fine faces' fluxes, so both levels see the same flux. That coupling is not symmetric, so the solver is BiCGStab,
!! preconditioned by a cycle that smooths the blocks around the base grid's multigrid cycle (m_multigrid). One rank
module m_multigrid_amr

    use m_derived_types
    use m_global_parameters
    use m_mpi_proxy
    use m_multigrid_levels
    use m_multigrid_exchange
    use m_multigrid, only: s_mg_cycle, s_mg_zero

    implicit none

    private; public :: s_mga_set_grid, s_mga_solve, s_mga_block_cells, s_finalize_multigrid_amr, mga_grid, mga_x, mga_h, mga_flux, mga_own, mga_lo, &
        & mga_last, mga_max_blocks

    integer, parameter :: mga_max_blocks = 256
    !> Slots of a grid's vectors: the diagonal, the face conductances (v_cond + d; cell j holds the face to j + 1, from j = -1),
    !! the cell weight (0 under a block), the right-hand side, the blocks' ghost shift, the solution, the BiCGStab vectors, and on
    !! the base grid the blocks' edge fluxes (mga_flux + d, indexed as the conductances) and the block over each cell (mga_own)
    integer, parameter :: v_diag = 1, v_cond = 1, v_w = 5, v_b = 6, mga_h = 7, mga_x = 8, v_r = 9, v_rh = 10, v_p = 11, v_v = 12, &
        & v_t = 13, v_y = 14, v_z = 15, mga_flux = 15, mga_own = 19, num_vec = 19
    integer, parameter, dimension(3, 3)           :: unit = reshape([1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
    type(mg_amr_grid), dimension(0:mga_max_blocks) :: mga_grid
    $:GPU_DECLARE(create='[mga_grid]')
    integer, dimension(3,0:mga_max_blocks) :: mga_last = -1  !< last cell index of each grid, per direction
    integer, dimension(3, mga_max_blocks)  :: mga_lo = 0     !< base cell under each block's first cell
    $:GPU_DECLARE(create='[mga_lo]')
    integer                                :: num_blocks = 0

contains

    !> Hand the current grid's system to the solve as grid g (0: the base grid, after its blocks; otherwise the entered block):
    !! diagonal d, face conductances (cx(j, k, l) couples cells j and j + 1, from j = -1), right-hand side b and initial guess x.
    !! A block also passes the field its ghost shift is built from (slot mga_h, ghosts included)
    impure subroutine s_mga_set_grid(g, d, cx, cy, cz, b, x, ghost)

        integer, intent(in)                        :: g
        real(wp), dimension(0:,0:,0:), intent(in)  :: d, b, x
        real(wp), dimension(-1:,0:,0:), intent(in) :: cx
        real(wp), dimension(0:,-1:,0:), intent(in) :: cy
        real(wp), dimension(0:,0:,-1:), intent(in) :: cz
        real(wp), dimension(idwbuff_alloc(1)%beg:,idwbuff_alloc(2)%beg:,idwbuff_alloc(3)%beg:), intent(in), optional :: ghost
        integer                                    :: j, k, l, gy, gz
        real(wp)                                   :: w
        logical                                    :: shift

        @:PROHIBIT(g > mga_max_blocks, "proj_method with amr: more blocks than mga_max_blocks")
        call s_mga_storage(g)
        if (g > 0) then
            mga_lo(1:num_dims,g) = amr_isect_lo(1:num_dims)
            $:GPU_UPDATE(device='[mga_lo]')
        end if
        gy = merge(1, 0, n > 0)
        gz = merge(1, 0, p > 0)
        shift = present(ghost)

        ! A face under or on the edge of a block carries no conductance on the base grid: the blocks' fluxes replace it
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, w]')
        do l = -gz, p + gz
            do k = -gy, n + gy
                do j = -1, m + 1
                    w = mga_grid(g)%v(j, k, l, v_w)
                    if (shift) mga_grid(g)%v(j, k, l, mga_h) = ghost(j, k, l)
                    if (j <= m .and. k <= n .and. l <= p) then
                        if (k >= 0 .and. l >= 0) mga_grid(g)%v(j, k, l, v_cond + 1) = cx(j, k, l)*w*mga_grid(g)%v(j + 1, k, l, v_w)
                        if (num_dims > 1 .and. j >= 0 .and. l >= 0) mga_grid(g)%v(j, k, l, v_cond + 2) = cy(j, k, &
                            & l)*w*mga_grid(g)%v(j, k + 1, l, v_w)
                        if (num_dims > 2 .and. j >= 0 .and. k >= 0) mga_grid(g)%v(j, k, l, v_cond + 3) = cz(j, k, &
                            & l)*w*mga_grid(g)%v(j, k, l + 1, v_w)
                        if (j >= 0 .and. k >= 0 .and. l >= 0) then
                            mga_grid(g)%v(j, k, l, v_diag) = d(j, k, l)
                            mga_grid(g)%v(j, k, l, v_b) = w*b(j, k, l)
                            mga_grid(g)%v(j, k, l, mga_x) = x(j, k, l)
                        end if
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_mga_set_grid

    !> Storage of grid g at the current grid's size; the base grid's also marks the cells its blocks cover
    impure subroutine s_mga_storage(g)

        integer, intent(in) :: g
        integer             :: gy, gz, blk
        integer             :: lo(3), hi(3)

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
        mga_grid(g)%v(:,:,:,v_w) = 1._wp
        if (g == 0) then
            num_blocks = amr_num_blocks
            do blk = 1, num_blocks
                @:PROHIBIT(amr_block_level(blk) /= 1 .or. mga_last(1, blk) < 0, "proj_method with amr: a block without a system")
                call s_mga_block_cells(blk, lo, hi)
                mga_grid(0)%v(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3),v_w) = 0._wp
                mga_grid(0)%v(lo(1):hi(1),lo(2):hi(2),lo(3):hi(3),mga_own) = real(blk, wp)
            end do
        end if
        $:GPU_UPDATE(device='[mga_grid(g)%v]')

    end subroutine s_mga_storage

    !> Base cells lo to hi under block g
    pure subroutine s_mga_block_cells(g, lo, hi)

        integer, intent(in)  :: g
        integer, intent(out) :: lo(3), hi(3)

        lo = mga_lo(:,g)
        hi = lo
        hi(1:num_dims) = lo(1:num_dims) + (mga_last(1:num_dims,g) + 1)/amr_ref_ratio - 1

    end subroutine s_mga_block_cells

    !> Solve the composite system from the guess in slot mga_x, to proj_tol relative to the initial residual (or a round-off floor
    !! relative to b), at most proj_max_iters iterations. Leaves the solution in mga_x, with the blocks' ghosts and the base cells
    !! under a block (the mean of its cells) filled, and the blocks' edge fluxes in the base grid's mga_flux slots. Returns the
    !! iterations taken, each two preconditioner cycles, and the final residual relative to the initial one (0 for none)
    impure subroutine s_mga_solve(iters, res)

        integer, intent(out)  :: iters
        real(wp), intent(out) :: res
        real(wp)              :: bnorm, rnorm, rtol, r0, rho, rho_new, alpha, beta, omega
        integer               :: it

        iters = 0
        res = 0._wp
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

    !> Couple the grids for the vector in slot iv: the base cells under a block take the mean of its cells, the blocks' ghosts the
    !! cells of a block they lie in or else their interpolant of the base grid (shifted if affine), and the base grid's mga_flux
    !! slots the blocks' edge fluxes
    impure subroutine s_mga_couple(iv, affine)

        integer, intent(in) :: iv
        logical, intent(in) :: affine
        integer             :: g

        do g = 1, num_blocks
            call s_mga_restrict(g, iv)
        end do
        do g = 1, num_blocks
            call s_mga_ghosts(g, iv, affine, .false.)
        end do
        call s_mga_edge_flux(iv)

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
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, diag, nb_sum]')
            do l = 0, nz
                do k = 0, ny
                    do j = 0, nx
                        call s_mga_row(g, ix, j, k, l, diag, nb_sum)
                        mga_grid(g)%v(j, k, l, iy) = diag*mga_grid(g)%v(j, k, l, ix) - nb_sum
                        if (g == 0) mga_grid(g)%v(j, k, l, iy) = mga_grid(g)%v(j, k, l, v_w)*(mga_grid(g)%v(j, k, l, &
                            & iy) + f_edge_div(j, k, l))
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do

    end subroutine s_mga_apply

    !> Row of grid g's operator at cell (j, k, l) for the vector in slot iv: diagonal and conductance-weighted neighbor sum
    pure subroutine s_mga_row(g, iv, j, k, l, diag, nb_sum)

        $:GPU_ROUTINE(function_name='s_mga_row', parallelism='[seq]', cray_inline=True)

        integer, intent(in)   :: g, iv, j, k, l
        real(wp), intent(out) :: diag, nb_sum
        real(wp)              :: c_lo, c_hi
        integer               :: d

        diag = mga_grid(g)%v(j, k, l, v_diag)
        nb_sum = 0._wp
        do d = 1, num_dims
            c_lo = mga_grid(g)%v(j - unit(1, d), k - unit(2, d), l - unit(3, d), v_cond + d)
            c_hi = mga_grid(g)%v(j, k, l, v_cond + d)
            diag = diag + c_lo + c_hi
            nb_sum = nb_sum + c_lo*mga_grid(g)%v(j - unit(1, d), k - unit(2, d), l - unit(3, d), &
                & iv) + c_hi*mga_grid(g)%v(j + unit(1, d), k + unit(2, d), l + unit(3, d), iv)
        end do

    end subroutine s_mga_row

    !> What the blocks' edge fluxes add to the base grid's row at cell (j, k, l): in through its low faces, out through its high
    pure function f_edge_div(j, k, l) result(div)

        $:GPU_ROUTINE(function_name='f_edge_div', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: j, k, l
        real(wp)            :: div
        integer             :: d

        div = 0._wp
        do d = 1, num_dims
            div = div + mga_grid(0)%v(j - unit(1, d), k - unit(2, d), l - unit(3, d), mga_flux + d) - mga_grid(0)%v(j, k, l, &
                & mga_flux + d)
        end do

    end function f_edge_div

    !> The base cells under block g take the mean of its cells, slot iv
    impure subroutine s_mga_restrict(g, iv)

        integer, intent(in) :: g, iv
        integer             :: j, k, l, a, b, c, ratio, kids, j0, j1, k0, k1, l0, l1, r1, r2, r3
        integer             :: lo(3), hi(3), rr(3)
        real(wp)            :: total

        ratio = amr_ref_ratio
        kids = ratio**num_dims
        call s_mga_block_cells(g, lo, hi)
        rr = merge(ratio - 1, 0, [1, 2, 3] <= num_dims)
        j0 = lo(1); j1 = hi(1)
        k0 = lo(2); k1 = hi(2)
        l0 = lo(3); l1 = hi(3)
        r1 = rr(1); r2 = rr(2); r3 = rr(3)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, a, b, c, total]', firstprivate='[ratio, kids]', &
                            & copyin='[lo]')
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
                    mga_grid(0)%v(j, k, l, iv) = total/real(kids, wp)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_mga_restrict

    !> Block g's ghosts of slot iv. A ghost inside another block takes that block's cell. Any other, unless siblings_only, is
    !! interpolated from the base grid: its centre lies off = (i + 1/2)/r - 1/2 base cells from its parent's along each direction
    !! (a locally uniform base grid), and it takes the base values interpolated linearly toward the next base cell on that side,
    !! plus the block's shift (mga_h) if affine
    impure subroutine s_mga_ghosts(g, iv, affine, siblings_only)

        integer, intent(in) :: g, iv
        logical, intent(in) :: affine, siblings_only
        integer             :: j, k, l, i, ratio, nx, ny, nz, gy, gz, side, own
        integer             :: lo(3), cell(3), idx(3), fi(3)
        real(wp)            :: off, val, val_c, shift

        ratio = amr_ref_ratio
        lo = mga_lo(:,g)
        nx = mga_last(1, g)
        ny = mga_last(2, g)
        nz = mga_last(3, g)
        gy = merge(1, 0, ny > 0)
        gz = merge(1, 0, nz > 0)
        shift = merge(1._wp, 0._wp, affine)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[i, j, k, l, cell, idx, fi, off, val, val_c, side, own]', &
                            & firstprivate='[ratio, shift, siblings_only]', copyin='[lo]')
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
                        own = nint(mga_grid(0)%v(cell(1), cell(2), cell(3), mga_own))
                        if (own > 0) then
                            fi = 0
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_dims
                                fi(i) = ratio*(cell(i) - mga_lo(i, own)) + modulo(idx(i), ratio)
                            end do
                            mga_grid(g)%v(j, k, l, iv) = mga_grid(own)%v(fi(1), fi(2), fi(3), iv)
                        else if (.not. siblings_only) then
                            val_c = mga_grid(0)%v(cell(1), cell(2), cell(3), iv)
                            val = val_c
                            $:GPU_LOOP(parallelism='[seq]')
                            do i = 1, num_dims
                                off = (real(modulo(idx(i), ratio), wp) + 0.5_wp)/real(ratio, wp) - 0.5_wp
                                side = merge(1, -1, off > 0._wp)
                                val = val + abs(off)*(mga_grid(0)%v(cell(1) + side*unit(1, i), cell(2) + side*unit(2, i), &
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

    !> The base grid's mga_flux slots: on each base face along a block's edge, the sum over its fine faces of the conductance
    !! times the difference of slot iv across the face (high less low), with the blocks' ghosts as they stand
    impure subroutine s_mga_edge_flux(iv)

        integer, intent(in) :: iv
        integer             :: g, d, side, j, k, l, a, b, c, ratio, fine_face, j0, j1, k0, k1, l0, l1, r1, r2, r3
        integer             :: lo(3), hi(3), flo(3), fhi(3), rr(3), fi(3)
        real(wp)            :: total

        ratio = amr_ref_ratio
        do g = 1, num_blocks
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
                                        & d]', copyin='[lo]')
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
                                mga_grid(0)%v(j, k, l, mga_flux + d) = total
                            end do
                        end do
                    end do
                    $:END_GPU_PARALLEL_LOOP()
                end do
            end do
        end do

    end subroutine s_mga_edge_flux

    !> Preconditioner, slot ir into slot iz: smooth the blocks with zero ghosts, give the base grid the residual it is left with
    !! (under a block, the sum of the block's, its ghosts in other blocks now filled), run the base grid's multigrid cycle, add
    !! its correction to the blocks and smooth them again against it and each other
    impure subroutine s_mga_precond(ir, iz)

        integer, intent(in) :: ir, iz
        integer             :: g, i, j, k, l, a, b, c, ratio, nx, ny, nz, j0, j1, k0, k1, l0, l1, r1, r2, r3
        integer             :: lo(3), hi(3), rr(3)
        real(wp)            :: diag, nb_sum, total

        ratio = amr_ref_ratio
        rr = merge(ratio - 1, 0, [1, 2, 3] <= num_dims)
        do g = 1, num_blocks
            call s_mga_zero(g, iz)
            do i = 1, proj_mg_sweeps
                call s_mga_smooth(g, ir, iz, 0)
                call s_mga_smooth(g, ir, iz, 1)
            end do
        end do
        do g = 1, num_blocks
            call s_mga_ghosts(g, iz, .false., .true.)
        end do
        call s_mga_edge_flux(iz)

        nx = mga_last(1, 0)
        ny = mga_last(2, 0)
        nz = mga_last(3, 0)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = 0, nz
            do k = 0, ny
                do j = 0, nx
                    mg_lev(1)%rhs(j, k, l) = mga_grid(0)%v(j, k, l, ir) - f_edge_div(j, k, l)
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()
        do g = 1, num_blocks
            call s_mga_block_cells(g, lo, hi)
            j0 = lo(1); j1 = hi(1)
            k0 = lo(2); k1 = hi(2)
            l0 = lo(3); l1 = hi(3)
            r1 = rr(1); r2 = rr(2); r3 = rr(3)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, a, b, c, diag, nb_sum, total]', firstprivate='[ratio]', &
                                & copyin='[lo]')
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
                                    call s_mga_row(g, iz, a, b, c, diag, nb_sum)
                                    total = total + mga_grid(g)%v(a, b, c, ir) - (diag*mga_grid(g)%v(a, b, c, iz) - nb_sum)
                                end do
                            end do
                        end do
                        mg_lev(1)%rhs(j, k, l) = total
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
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
        do g = 1, num_blocks
            lo = mga_lo(:,g)
            nx = mga_last(1, g)
            ny = mga_last(2, g)
            nz = mga_last(3, g)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', firstprivate='[ratio]', copyin='[lo]')
            do l = 0, nz
                do k = 0, ny
                    do j = 0, nx
                        mga_grid(g)%v(j, k, l, iz) = mga_grid(g)%v(j, k, l, iz) + mga_grid(0)%v(lo(1) + j/ratio, &
                                 & lo(2) + k/ratio, lo(3) + l/ratio, iz)
                    end do
                end do
            end do
            $:END_GPU_PARALLEL_LOOP()
        end do
        do g = 1, num_blocks
            call s_mga_ghosts(g, iz, .false., .false.)
        end do
        do g = 1, num_blocks
            do i = 1, proj_mg_sweeps
                call s_mga_smooth(g, ir, iz, 1)
                call s_mga_smooth(g, ir, iz, 0)
            end do
        end do

    end subroutine s_mga_precond

    !> One red-black Gauss-Seidel half-sweep of the given color on block g: slot iz toward the solution for slot ir
    impure subroutine s_mga_smooth(g, ir, iz, color)

        integer, intent(in) :: g, ir, iz, color
        integer             :: j, k, l, nx, ny, nz
        real(wp)            :: diag, nb_sum

        nx = mga_last(1, g)
        ny = mga_last(2, g)
        nz = mga_last(3, g)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l, diag, nb_sum]')
        do l = 0, nz
            do k = 0, ny
                do j = 0, nx
                    if (mod(j + k + l, 2) == color) then
                        call s_mga_row(g, iz, j, k, l, diag, nb_sum)
                        mga_grid(g)%v(j, k, l, iz) = (mga_grid(g)%v(j, k, l, ir) + nb_sum)/diag
                    end if
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_mga_smooth

    !> Zero slot iv of grid g, ghosts included
    impure subroutine s_mga_zero(g, iv)

        integer, intent(in) :: g, iv
        integer             :: j, k, l, gy, gz, nx, ny, nz

        gy = merge(1, 0, mga_last(2, g) > 0)
        gz = merge(1, 0, mga_last(3, g) > 0)
        nx = mga_last(1, g)
        ny = mga_last(2, g)
        nz = mga_last(3, g)
        $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
        do l = -gz, nz + gz
            do k = -gy, ny + gy
                do j = -1, nx + 1
                    mga_grid(g)%v(j, k, l, iv) = 0._wp
                end do
            end do
        end do
        $:END_GPU_PARALLEL_LOOP()

    end subroutine s_mga_zero

    !> Slot io = a*(slot ia) + b*(slot ib) over the cells of every grid
    impure subroutine s_mga_comb(io, a, ia, b, ib)

        integer, intent(in)  :: io, ia, ib
        real(wp), intent(in) :: a, b
        integer              :: g, j, k, l, nx, ny, nz

        do g = 0, num_blocks
            nx = mga_last(1, g)
            ny = mga_last(2, g)
            nz = mga_last(3, g)
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]')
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

    !> Inner product of slots ia and ib over the cells of every grid; a residual is zero in the base cells under a block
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
            $:GPU_PARALLEL_LOOP(collapse=3, private='[j, k, l]', reduction='[[loc]]', reductionOp='[+]')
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

    end subroutine s_finalize_multigrid_amr

end module m_multigrid_amr
