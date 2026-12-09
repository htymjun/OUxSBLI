! TURB: forced weakly compressible 2D turbulence (Taylor-Green forcing at kf = 21, linear friction,
! cooling of the mean internal energy) on the periodic box [0, 2 pi)^2, deterministic (FLUCT = False).
! Gas constant R = 1, gamma = 1.4, Pr = 0.71; c0 = uref / mach, T0 = c0^2 / (gamma R), dt = cfl dx / c0.
!
! calc.sh: stage 0 spins up for tspin (outputs 0 and 1), stage 1 restarts from its final state and writes
! nsample outputs, one every nt dt (output index i at t = i nt dt after the spin-up).
! tsample = 0.2 (nt dt = 0.20009 at 1024^2): resolves the acoustic period 2 pi / (c0 k) = 2.45 / k in
! time up to k = 5 (Nyquist); 1000 outputs span 200 time units. Vortical quantities stay correlated
! from one output to the next (autocorrelation ~0.8-0.9 at a lag of 0.5, integral scales 1-4.2).
! tspin = 80: from the pseudo-sound init.dat (t = 270 of the incompressible run), rms p_ac overshoots
! and is stationary from t = 350.
module mod_globals
  use cudafor
  implicit none
  integer, parameter         :: dimension   = 2
#ifdef PREC_FP32
  integer, parameter         :: sp          = kind(1.e0) ! PREC = 'FP32' (config.fypp)
#else
  integer, parameter         :: sp          = kind(1.d0) ! single or double
#endif
  real(sp), parameter        :: threshold   = 0.4_sp
  real(8), parameter         :: blt         = 1.d-3

  ! mesh (H = ORDER / 2 = 3 ghost layers)
  real(8), parameter :: pi = acos(-1.d0)
  integer, parameter :: N  = 1024
  integer, parameter :: H  = 3
  real(8), parameter :: Lx = 2.d0 * pi
  real(8), parameter :: Ly = 2.d0 * pi
  integer, parameter :: nx = N + 2 * H
  integer, parameter :: ny = N + 2 * H
  real(8), parameter :: dx = Lx / dble(N)

  type(dim3), parameter :: threadsE  = dim3(32,1,1)
  type(dim3), parameter :: threadsF  = dim3(32,4,1)
  type(dim3), parameter :: threadsEv = dim3(32,1,1)
  type(dim3), parameter :: threadsFv = dim3(32,4,1)
  type(dim3), parameter :: threads   = dim3(32,4,1)
  type(dim3) :: blocksE, blocksF, blocksEv, blocksFv, blocks

  ! physical properties
  real(8), parameter :: gamma = 1.4d0
  real(8), parameter :: Pr    = 0.71d0
  real(8), parameter :: Prt   = 0.9d0
  real(8), parameter :: R     = 1.d0

  ! flow
  real(8), parameter :: rho0 = 1.d0
  real(8), parameter :: uref = 0.77d0
  real(8), parameter :: mach = 0.3d0
  real(8), parameter :: nu   = 1.d-4
  real(8), parameter :: fric = 0.05d0
  real(8), parameter :: f0   = 1.d0
  integer, parameter :: kfx  = 21
  integer, parameter :: kfy  = 21
  real(8), parameter :: cool = 1.d0
  real(8), parameter :: kbt  = 0.d0   ! kB T0 / rho0 (FLUCT = True only)
  integer, parameter :: seed = 1
  real(8), parameter :: c0   = uref / mach
  real(8), parameter :: T0   = c0 * c0 / (gamma * R)
  real(8), parameter :: p0   = rho0 * R * T0
  real(8), parameter :: mu0  = rho0 * nu
  real(8), parameter :: kB   = kbt * rho0 / T0

  ! time
  real(8), parameter :: cfl     = 0.1d0
  real(8), parameter :: dt      = cfl * dx / c0
  real(8), parameter :: tspin   = 80.d0    ! spin-up, not sampled
  real(8), parameter :: tsample = 0.2d0    ! output interval
  integer, parameter :: nsample = 1000     ! outputs after the spin-up
  integer, parameter :: stage   = 0        ! set by calc.sh
  integer, parameter :: nt   = merge(nint(tspin / dt), nint(tsample / dt), stage == 0)
  integer, parameter :: np   = merge(1, nsample, stage == 0)
  integer, parameter :: step_offset = 0
  real(8), parameter :: tend = dble(np) * dble(nt) * dt
end module mod_globals
