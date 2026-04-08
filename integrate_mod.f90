module integrate_mod
  use params_mod
  use particles_mod
  use forces_mod
  implicit none

contains

  subroutine do_timestep(dt)
    real(dp), intent(in) :: dt
    integer :: i

    call zero_forces()
    call add_gravity()
    call compute_particle_contacts()
    call compute_wall_contacts()

    ! Semi-implicit Euler integration
    do i = 1, N_particles
       ! v^{n+1} = v^n + F/m * dt
       vel(:, i) = vel(:, i) + (force(:, i) / mass(i)) * dt
       ! x^{n+1} = x^n + v^{n+1} * dt
       pos(:, i) = pos(:, i) + vel(:, i) * dt
    end do
  end subroutine do_timestep

end module integrate_mod
