!>
!! @file
!! @brief Contains module m_projection_helpers

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief Helpers of the pressure projection (m_projection): loop bounds, the face formulas its kernels share and its grid metrics
module m_projection_helpers

    use m_derived_types
    use m_global_parameters

    implicit none

    ! Grid metrics, read as arrays: as device functions of a cell index, NVHPC 26.3 evaluates them at index 0 in every cell.
    ! rad_cc, rad_fc: radial metric of a cell volume and of a radial face area, the radius on a cylindrical grid and one otherwise.
    ! arc_cc: extent of a cell in z, but on a 3D cylindrical grid the chord of its arc over the radius, 2 sin(dz/2): the faces carry
    ! point values, and with the chord a uniform flow has no divergence (as m_rhs's azimuthal sweep).
    ! wt_fy: weight of cell k + 1 in a value interpolated to the radial face above row k. gscale_y: scale of a two-point gradient
    ! across that face. Both differ from 1/2 and 1 at the first face of a 2D axisymmetric grid alone, whose half-width axis cell
    ! puts it a third of the way from y_cc(0) to y_cc(1); fields are even in r, so the gradient midway reaches the face scaled by
    ! the ratio of the radii.
    ! dist_x, dist_y, dist_z: distance from a cell center to the next, as a two-point gradient needs it (dist_y holds gscale_y,
    ! dist_z is per unit rad_cc)
    real(wp), allocatable, dimension(:) :: rad_cc, rad_fc, arc_cc, wt_fy, gscale_y, dist_x, dist_y, dist_z
    $:GPU_DECLARE(create='[rad_cc, rad_fc, arc_cc, wt_fy, gscale_y, dist_x, dist_y, dist_z]')

    private; public :: s_proj_set_bounds, f_wall_face, f_azim_face_vel, f_cond, f_face_dvel_p, f_capillary_accel, f_normal, &
        & s_initialize_proj_metrics, s_finalize_proj_metrics, rad_cc, rad_fc, arc_cc, wt_fy, gscale_y, dist_x, dist_y, dist_z

contains

    !> Fill the grid metrics over the buffered cells
    impure subroutine s_initialize_proj_metrics()

        integer :: i

        @:ALLOCATE(dist_x(idwbuff(1)%beg:idwbuff(1)%end), dist_y(idwbuff(2)%beg:idwbuff(2)%end), &
                   & dist_z(idwbuff(3)%beg:idwbuff(3)%end))
        @:ALLOCATE(rad_cc(idwbuff(2)%beg:idwbuff(2)%end), rad_fc(idwbuff(2)%beg - 1:idwbuff(2)%end))
        @:ALLOCATE(wt_fy(idwbuff(2)%beg:idwbuff(2)%end), gscale_y(idwbuff(2)%beg - 1:idwbuff(2)%end))
        @:ALLOCATE(arc_cc(idwbuff(3)%beg:idwbuff(3)%end))

        rad_cc = 1._wp; rad_fc = 1._wp; arc_cc = 1._wp; wt_fy = 0.5_wp; gscale_y = 1._wp
        dist_x = 1._wp; dist_y = 1._wp; dist_z = 1._wp

        if (cyl_coord) then
            rad_cc = y_cc(idwbuff(2)%beg:idwbuff(2)%end)
            rad_fc = y_cb(idwbuff(2)%beg - 1:idwbuff(2)%end)
        end if
        if (p > 0) then
            arc_cc = dz(idwbuff(3)%beg:idwbuff(3)%end)
            if (grid_geometry == 3) arc_cc = 2._wp*sin(0.5_wp*arc_cc)
        end if
        if (grid_geometry == 2) then
            do i = idwbuff(2)%beg, idwbuff(2)%end - 1
                wt_fy(i) = (y_cb(i) - y_cc(i))/(y_cc(i + 1) - y_cc(i))
                if (y_cb(i - 1) <= 0._wp .and. y_cb(i) > 0._wp) gscale_y(i) = 2._wp*y_cb(i)/(y_cc(i) + y_cc(i + 1))
            end do
        end if
        do i = idwbuff(1)%beg, idwbuff(1)%end - 1
            dist_x(i) = 0.5_wp*(dx(i) + dx(i + 1))
        end do
        do i = idwbuff(2)%beg, idwbuff(2)%end - 1
            dist_y(i) = 0.5_wp*(dy(i) + dy(i + 1))/gscale_y(i)
        end do
        do i = idwbuff(3)%beg, idwbuff(3)%end - 1
            dist_z(i) = 0.5_wp*(arc_cc(i) + arc_cc(i + 1))
        end do
        $:GPU_UPDATE(device='[rad_cc, rad_fc, arc_cc, wt_fy, gscale_y, dist_x, dist_y, dist_z]')

    end subroutine s_initialize_proj_metrics

    impure subroutine s_finalize_proj_metrics()

        @:DEALLOCATE(rad_cc, rad_fc, arc_cc, wt_fy, gscale_y, dist_x, dist_y, dist_z)

    end subroutine s_finalize_proj_metrics

    !> Loop bounds over the cells (0 to m, n, p), but from lo to hi along direction d
    pure subroutine s_proj_set_bounds(d, lo, hi, bounds)

        integer, intent(in)                              :: d, lo, hi
        type(int_bounds_info), dimension(3), intent(out) :: bounds

        bounds(:)%beg = 0
        bounds(1)%end = m
        bounds(2)%end = n
        bounds(3)%end = p
        bounds(d)%beg = lo
        bounds(d)%end = hi

    end subroutine s_proj_set_bounds

    !> A wall face: its normal velocity vanishes
    pure function f_wall_face(code) result(is_wall)

        $:GPU_ROUTINE(function_name='f_wall_face', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: code
        logical             :: is_wall

        is_wall = code == BC_REFLECTIVE .or. code == BC_SLIP_WALL .or. code == BC_NO_SLIP_WALL

    end function f_wall_face

    !> Azimuthal velocity on the face between two cells of a ring from their (u_r, u_theta), each turned to the face's basis by its
    !! half angle: exact for a uniform flow, whose components vary around the ring
    pure function f_azim_face_vel(ur_a, ut_a, ur_b, ut_b, half_a, half_b) result(u_f)

        $:GPU_ROUTINE(function_name='f_azim_face_vel', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: ur_a, ut_a, ur_b, ut_b, half_a, half_b
        real(wp)             :: u_f

        u_f = 0.5_wp*(ut_a*cos(half_a) - ur_a*sin(half_a) + ut_b*cos(half_b) + ur_b*sin(half_b))

    end function f_azim_face_vel

    !> Face conductance A_f/(rho_f*d_f) with the arithmetic face density
    pure function f_cond(rho_a, rho_b, area, dist) result(cond)

        $:GPU_ROUTINE(function_name='f_cond', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: rho_a, rho_b, area, dist
        real(wp)             :: cond

        cond = 2._wp*area/(max(rho_a + rho_b, sgm_eps)*dist)

    end function f_cond

    !> Pressure correction of a face velocity, tau*grad(p)/rho_f with the operator's own conductance (area 1), so div(u_face)
    !! matches the solved pressure exactly
    pure function f_face_dvel_p(rho_a, rho_b, dist, p_a, p_b, tau) result(dvel)

        $:GPU_ROUTINE(function_name='f_face_dvel_p', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: rho_a, rho_b, dist, p_a, p_b, tau
        real(wp)             :: dvel

        dvel = tau*f_cond(rho_a, rho_b, 1._wp, dist)*(p_b - p_a)

    end function f_face_dvel_p

    !> Well-balanced (Brackbill CSF) capillary acceleration of a face
    pure function f_capillary_accel(kappa_a, kappa_b, w_a, w_b, c_a, c_b, rho_a, rho_b, dist) result(acc)

        $:GPU_ROUTINE(function_name='f_capillary_accel', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: kappa_a, kappa_b, w_a, w_b, c_a, c_b, rho_a, rho_b, dist
        real(wp)             :: acc

        acc = 0._wp
        if (w_a + w_b > 0._wp) acc = 2._wp*sigma*(w_a*kappa_a + w_b*kappa_b)/(w_a + w_b)*(c_b - c_a)/(dist*max(rho_a + rho_b, &
            & sgm_eps))

    end function f_capillary_accel

    !> Interface normal component, grad_d(c)/|grad(c)|; zero outside the interface band
    pure function f_normal(grad_d, grad_mag) result(nd)

        $:GPU_ROUTINE(function_name='f_normal', parallelism='[seq]', cray_inline=True)

        real(wp), intent(in) :: grad_d, grad_mag
        real(wp)             :: nd

        nd = 0._wp
        if (grad_mag > capillary_cutoff) nd = grad_d/grad_mag

    end function f_normal

end module m_projection_helpers
