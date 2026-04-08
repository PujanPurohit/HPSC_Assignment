module params_mod
  implicit none
  integer, parameter :: dp = kind(1.d0)

  real(dp) :: gravity = 9.81_dp
  
  ! Domain size
  real(dp), parameter :: Lx = 10.0_dp
  real(dp), parameter :: Ly = 10.0_dp
  real(dp), parameter :: Lz = 10.0_dp

  ! Contact parameters for linear spring-dashpot
  real(dp), parameter :: k_n = 1.0e5_dp
  real(dp), parameter :: gamma_n = 100.0_dp

  ! Numerical
  real(dp), parameter :: dt_default = 1.0e-4_dp
end module params_mod
