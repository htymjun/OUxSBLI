! TURB: initial state from restart.dat (recal/Q00001.dat of the previous calc.sh stage: float64
! Q(nx,ny,4) with ghost layers, stream) if present, else init.dat (raw state, io_raw), else a gas at rest; Taylor-Green
! forcing tabulated at the cns2d cell positions x = (i - H - 1) dx (OUxSBLI's cyclic grid puts its cell
! centres at x + dx/2; the forcing follows the cns2d indices so that both codes force the same cells).
module set
  use mod_globals, only : nx, ny, gamma, R
  use mod_constant, only : id_accuracy
  use set_bc_common
  use set_coordinate
  use io_raw
  use mod_rng, only : rng_step0
  implicit none
contains
  subroutine set_grid(myrank, nx, ny, Lx, Ly, xc, yc, dx, dy)
    integer, intent(in)  :: myrank, nx, ny
    real(8), intent(in)  :: Lx, Ly
    real(8), intent(out) :: xc(nx), yc(ny), dx(nx-1), dy(ny-1)
    call set_grid_cyclic(id_accuracy, nx, ny, Lx, Ly, xc, yc, dx, dy)
  end subroutine set_grid


  subroutine set_init(myrank, nx, ny, x, y, Q)
    use mod_globals, only : rho0, p0
    integer, intent(in)  :: myrank, nx, ny
    real(8), intent(in)  :: x(nx), y(ny)
    real(8), intent(out) :: Q(nx,ny,4)
    real(8) t0
    integer step0
    logical ok
    inquire(file="restart.dat", exist=ok)
    if (ok) then
      open(10, file="restart.dat", action="read", form="unformatted", access="stream", status="old")
      read(10) Q
      close(10)
      print *, "initial state: restart.dat"
      return
    endif
    call read_raw("init.dat", nx, ny, Q, t0, step0, ok)
    if (ok) then
      rng_step0 = step0
      print *, "initial state init.dat: t =", t0, " step =", step0
    else
      Q(:,:,1) = rho0
      Q(:,:,2) = 0.d0
      Q(:,:,3) = 0.d0
      Q(:,:,4) = p0 / (gamma - 1.d0)
      print *, "initial state: gas at rest"
    endif
  end subroutine set_init


  subroutine set_force(nx, ny, x, y, fx, fy)
    use mod_globals, only : f0, kfx, kfy, dx, H
    integer, intent(in)  :: nx, ny
    real(8), intent(in)  :: x(nx), y(ny)
    real(8), intent(out) :: fx(nx,ny), fy(nx,ny)
    real(8) xi, yj
    integer i, j
    do j = 1, ny
      yj = dble(j - H - 1) * dx
      do i = 1, nx
        xi = dble(i - H - 1) * dx
        fx(i,j) = f0 * sin(kfx * xi) * cos(kfy * yj)
        fy(i,j) = -f0 * (dble(kfx) / dble(kfy)) * cos(kfx * xi) * sin(kfy * yj)
      enddo
    enddo
  end subroutine set_force


  subroutine set_bc(myrank, nx, ny, Jacobian, Q_1, Q_2, Q_3, Q_4)
    integer, intent(in), value     :: myrank, nx, ny
    REAL_W, intent(in), device     :: Jacobian(nx,ny)
    REAL_T, intent(inout), device  :: Q_1(nx,ny), Q_2(nx,ny), Q_3(nx,ny), Q_4(nx,ny)
    call set_bc_cyclic(id_accuracy, nx, ny, Q_1, Q_2, Q_3, Q_4)
  end subroutine set_bc
end module set
