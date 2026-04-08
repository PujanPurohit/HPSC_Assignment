module particles_mod
  use params_mod
  implicit none

  integer :: N_particles = 0
  
  ! Structure of arrays for standard efficient access
  real(dp), allocatable :: pos(:,:)    ! (3, N)
  real(dp), allocatable :: vel(:,:)    ! (3, N)
  real(dp), allocatable :: force(:,:)  ! (3, N)
  real(dp), allocatable :: mass(:)     ! (N)
  real(dp), allocatable :: radius(:)   ! (N)

contains

  subroutine allocate_particles(N)
    integer, intent(in) :: N
    N_particles = N
    allocate(pos(3, N))
    allocate(vel(3, N))
    allocate(force(3, N))
    allocate(mass(N))
    allocate(radius(N))

    pos = 0.0_dp
    vel = 0.0_dp
    force = 0.0_dp
    mass = 1.0_dp
    radius = 0.1_dp
  end subroutine allocate_particles

  subroutine deallocate_particles()
    if (allocated(pos)) deallocate(pos)
    if (allocated(vel)) deallocate(vel)
    if (allocated(force)) deallocate(force)
    if (allocated(mass)) deallocate(mass)
    if (allocated(radius)) deallocate(radius)
  end subroutine deallocate_particles

end module particles_mod
