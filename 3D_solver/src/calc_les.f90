#ifdef PREC_DF
#define PURE
#else
#define PURE pure
#endif
!> Module for Large-Eddy Simulation (LES) subgrid-scale modeling
!> Implements the stimulated small-scale (SMS) eddy-viscosity model
!>
!> The test filter T(x) = x0 + 1/4 * (sum of 6 face neighbours - 6 x0) is only
!> needed at the centre (for qc2) and through its central differences.  Those
!> are written out directly, so each velocity component reads the 25-point
!> diamond |di|+|dj|+|dk| <= 2 straight from global memory instead of copying
!> a 5x5x5 block into local arrays and filtering all 27 points of it.
module calc_les
  use mod_prec
  use mod_constant, only : tan10deg2
  implicit none
  private
  public calc_mut
contains

  !> Gradients of one velocity component, unfiltered (g) and test-filtered (gh),
  !> plus qd = x0 - T(x)0.  Near the boundary the filter is skipped (gh = g, qd = 0).
  !$dir inline
  PURE attributes(device) subroutine grad_and_filter(nx, ny, nz, i, j, k, dx, dy, dz, interior, q, g, gh, qd)
    integer, intent(in), value              :: nx, ny, nz, i, j, k
    real(8), intent(in), value              :: dx, dy, dz  !< inverse grid spacing
    logical, intent(in), value              :: interior    !< 25-point diamond is inside the domain
    REAL_T, intent(in), device, contiguous :: q(nx,ny,nz)
    REAL_T, intent(out) :: g(3), gh(3), qd
    REAL_T q0, xm, xp, ym, yp, zm, zp
    REAL_T ddx, ddy, ddz

    q0 = q(i,j,k)
    xm = q(i-1,j,k); xp = q(i+1,j,k)
    ym = q(i,j-1,k); yp = q(i,j+1,k)
    zm = q(i,j,k-1); zp = q(i,j,k+1)
    ! u(+1) - u(-1) along each direction
    ddx = xp - xm
    ddy = yp - ym
    ddz = zp - zm
    g(1) = 0.5d0 * ddx * dx
    g(2) = 0.5d0 * ddy * dy
    g(3) = 0.5d0 * ddz * dz

    if (interior) then
      ! T(+e) - T(-e) = -1/2 (u(+e) - u(-e))
      !               + 1/4 [u(+2e) - u(-2e) + sum_{s _|_ e} (u(+e+s) - u(-e+s))]
      gh(1) = 0.5d0 * dx * (-0.5d0 * ddx + 0.25d0 * ( &
              (q(i+2,j,k) - q(i-2,j,k)) &
            + (q(i+1,j-1,k) - q(i-1,j-1,k)) + (q(i+1,j+1,k) - q(i-1,j+1,k)) &
            + (q(i+1,j,k-1) - q(i-1,j,k-1)) + (q(i+1,j,k+1) - q(i-1,j,k+1))))
      gh(2) = 0.5d0 * dy * (-0.5d0 * ddy + 0.25d0 * ( &
              (q(i,j+2,k) - q(i,j-2,k)) &
            + (q(i-1,j+1,k) - q(i-1,j-1,k)) + (q(i+1,j+1,k) - q(i+1,j-1,k)) &
            + (q(i,j+1,k-1) - q(i,j-1,k-1)) + (q(i,j+1,k+1) - q(i,j-1,k+1))))
      gh(3) = 0.5d0 * dz * (-0.5d0 * ddz + 0.25d0 * ( &
              (q(i,j,k+2) - q(i,j,k-2)) &
            + (q(i-1,j,k+1) - q(i-1,j,k-1)) + (q(i+1,j,k+1) - q(i+1,j,k-1)) &
            + (q(i,j-1,k+1) - q(i,j-1,k-1)) + (q(i,j+1,k+1) - q(i,j+1,k-1))))
      ! x0 - T(x)0 = -1/4 (sum of 6 neighbours - 6 x0)
      qd = -0.25d0 * ((xm - q0) + (xp - q0) + (ym - q0) + (yp - q0) + (zm - q0) + (zp - q0))
    else
      gh = g
      qd = 0.d0
    endif
  end subroutine grad_and_filter


  !> SMS eddy viscosity from the resolved (g*) and test-filtered (h*) velocity gradients
  !> g*(1:3) = d/dx, d/dy, d/dz of u, v, w
  !$dir inline
  PURE attributes(device) function SMS(gu, gv, gw, hu, hv, hw, dx, dy, dz, qc2) result(nut)
    REAL_T, intent(in) :: gu(3), gv(3), gw(3), hu(3), hv(3), hw(3)
    real(8), intent(in), value :: dx, dy, dz
    REAL_T, intent(in) :: qc2
    REAL_T nut, rtheta, ftheta, vor(3), vorh(3), vorticity_diff(3), vor2, vorh2, vorticity_diff2, svor2, tan2, S2
    REAL_T sv
    real(8) a1, a2, la1, la2, delta
    real(8), parameter :: Cm = 0.06d0
    ! alpha = 0.5 is hard-wired below: S2**(alpha/2) * qc2**((1-alpha)/2) = (S2*qc2)**(1/4),
    ! delta**(1+alpha) = delta*sqrt(delta)

    vor(1)  = gw(2) - gv(3)
    vor(2)  = gu(3) - gw(1)
    vor(3)  = gv(1) - gu(2)

    vorh(1) = hw(2) - hv(3)
    vorh(2) = hu(3) - hw(1)
    vorh(3) = hv(1) - hu(2)

    vorticity_diff(1) = vor(1) - vorh(1)
    vorticity_diff(2) = vor(2) - vorh(2)
    vorticity_diff(3) = vor(3) - vorh(3)

    vor2  = vor(1)**2  + vor(2)**2  + vor(3)**2
    vorh2 = vorh(1)**2 + vorh(2)**2 + vorh(3)**2
    vorticity_diff2 = vorticity_diff(1)**2 + vorticity_diff(2)**2 + vorticity_diff(3)**2

    sv    = 2.d0 * sqrt(vor2 * vorh2)
    svor2 = sv + vorh2 + vor2 - vorticity_diff2

    if (abs(svor2) < 1.d-30) then
      tan2 = 0.d0
    else
      tan2 = (sv - vorh2 - vor2 + vorticity_diff2) / svor2
    endif

    rtheta = tan2 / tan10deg2
    ftheta = min(1.d0, rtheta**2)

    S2 = 2.d0 * (gu(1)**2 + gv(2)**2 + gw(3)**2) + ((gv(1) + gu(2))**2 + (gw(2) + gv(3))**2 + (gu(3) + gw(1))**2)
    ! aspect ratio
    a1    = min(dx, dy, dz) / dx
    a2    = min(dx, dy, dz) / dy
    la1   = log(a1)
    la2   = log(a2)
    delta = cosh(sqrt(4.d0 * (la1**2 - la1 * la2 + la2**2) / 27.d0)) * (dx * dy * dz)**(-1.d0/3.d0)
    nut   = ftheta * Cm * sqrt(sqrt(S2 * qc2)) * (delta * sqrt(delta))
  end function SMS


  PURE attributes(global) subroutine calc_mut(nx, ny, nz, dx, dy, dz, Q_1, Q_2, Q_3, Q_4, mut, qc2)
    integer, intent(in), value               :: nx, ny, nz
    real(8), intent(in), device, contiguous  :: dx(nx-1), dy(ny-1), dz(nz-1)
    REAL_T, intent(in), device, contiguous :: Q_1(nx,ny,nz), Q_2(nx,ny,nz), Q_3(nx,ny,nz), Q_4(nx,ny,nz)
    REAL_T, intent(out), device, contiguous :: mut(nx,ny,nz), qc2(nx,ny,nz)
    integer i, j, k
    logical interior
    real(8) dxi, dyi, dzi
    REAL_T gu(3), gv(3), gw(3), hu(3), hv(3), hw(3), du, dv, dw, q2
    i = (blockIdx%x-1)*blockDim%x + threadIdx%x + 1
    j = (blockIdx%y-1)*blockDim%y + threadIdx%y + 1
    k = (blockIdx%z-1)*blockDim%z + threadIdx%z + 1
    if (i < 2 .or. nx-1 < i .or. j < 2 .or. ny-1 < j .or. k < 2 .or. nz-1 < k) return
    interior = (3<=i .and. i<=nx-2 .and. 3<=j .and. j<=ny-2 .and. 3<=k .and. k <=nz-2)
    dxi = dx(i); dyi = dy(j); dzi = dz(k)
    call grad_and_filter(nx, ny, nz, i, j, k, dxi, dyi, dzi, interior, Q_2, gu, hu, du)
    call grad_and_filter(nx, ny, nz, i, j, k, dxi, dyi, dzi, interior, Q_3, gv, hv, dv)
    call grad_and_filter(nx, ny, nz, i, j, k, dxi, dyi, dzi, interior, Q_4, gw, hw, dw)
    q2 = 0.5d0 * (du**2 + dv**2 + dw**2)
    qc2(i,j,k) = q2
    mut(i,j,k) = Q_1(i,j,k) * SMS(gu, gv, gw, hu, hv, hw, dxi, dyi, dzi, q2)
  end subroutine calc_mut
end module calc_les
