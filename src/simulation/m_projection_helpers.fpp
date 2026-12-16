!>
!! @file
!! @brief Contains module m_projection_helpers

#:include 'case.fpp'
#:include 'macros.fpp'

!> @brief Stateless helpers of the pressure projection (m_projection): loop bounds and the face formulas its kernels share
module m_projection_helpers

    use m_derived_types
    use m_global_parameters

    implicit none

    private; public :: s_proj_set_bounds, f_wall_face, f_cell_radius, f_face_radius, f_arc, f_face_dist, f_axis_grad_scale, &
        & f_azim_face_vel, f_cond, f_face_dvel_p, f_capillary_accel, f_normal

contains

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

    !> Radial metric of the volume of the cells of row k and of the area of their axial faces: their radius on a cylindrical grid
    pure function f_cell_radius(k) result(r)

        $:GPU_ROUTINE(function_name='f_cell_radius', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: k
        real(wp)            :: r

        r = 1._wp
        if (cyl_coord) r = y_cc(k)

    end function f_cell_radius

    !> Radial metric of the area of the radial face between rows k and k + 1: its radius, zero on the axis
    pure function f_face_radius(k) result(r)

        $:GPU_ROUTINE(function_name='f_face_radius', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: k
        real(wp)            :: r

        r = 1._wp
        if (cyl_coord) r = y_cb(k)

    end function f_face_radius

    !> Extent of the cells of plane l in z: dz, but on a 3D cylindrical grid the chord of their arc over the radius, 2 sin(dz/2).
    !! The faces carry point values, and with the chord a uniform flow has no divergence (as m_rhs's azimuthal sweep)
    pure function f_arc(l) result(arc)

        $:GPU_ROUTINE(function_name='f_arc', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: l
        real(wp)            :: arc

        arc = dz(l)
        if (grid_geometry == 3) arc = 2._wp*sin(0.5_wp*dz(l))

    end function f_arc

    !> The first radial face of a 2D axisymmetric grid is not midway between its cells, because the axis cell has half the width of
    !! the rest. A two-point difference across that face is the gradient midway between the two centers; every field is even in r,
    !! so its gradient is odd and reaches the face scaled by the ratio of the two radii. One for every other face
    pure function f_axis_grad_scale(k) result(scale)

        $:GPU_ROUTINE(function_name='f_axis_grad_scale', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: k
        real(wp)            :: scale

        scale = 1._wp
        if (grid_geometry == 2) then
            if (y_cb(k - 1) <= 0._wp .and. y_cb(k) > 0._wp) scale = 2._wp*y_cb(k)/(y_cc(k) + y_cc(k + 1))
        end if

    end function f_axis_grad_scale

    !> Distance from the center of cell (j, k, l) to that of the next cell in direction dir, as its two-point gradient needs it
    !! (f_axis_grad_scale)
    pure function f_face_dist(dir, j, k, l) result(dist)

        $:GPU_ROUTINE(function_name='f_face_dist', parallelism='[seq]', cray_inline=True)

        integer, intent(in) :: dir, j, k, l
        real(wp)            :: dist

        select case (dir)
        case (1)
            dist = 0.5_wp*(dx(j) + dx(j + 1))
        case (2)
            dist = 0.5_wp*(dy(k) + dy(k + 1))/f_axis_grad_scale(k)
        case default
            dist = 0.5_wp*(dz(l) + dz(l + 1))
            if (grid_geometry == 3) dist = y_cc(k)*0.5_wp*(f_arc(l) + f_arc(l + 1))
        end select

    end function f_face_dist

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
