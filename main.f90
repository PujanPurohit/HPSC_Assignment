program main
  use params_mod
  use particles_mod
  use integrate_mod
  use io_mod
  implicit none

  integer :: test_id, N
  real(dp) :: t, dt, t_max
  integer :: step_count, IOU
  real(dp) :: analytical_x, analytical_y, analytical_z, analytical_vz, error_z
  character(len=10) :: arg
  ! Variables for analytical Test 3
  integer :: ana_state
  real(dp) :: ana_t0, ana_z0, ana_v0, dt_hit, dt_prime, ana_u, ana_v
  real(dp) :: A, B, omega_d, alpha, u_p, guess_t
  integer :: iter
  real(dp) :: KE
  integer :: i
  real(dp) :: start_time, end_time  ! For timing

  
  test_id = 3 ! Default to Bounce (1: Free Fall, 2: Const Vel, 3: Bounce, 4: Simulation)
  N = 1
  if (command_argument_count() >= 1) then
      call get_command_argument(1, arg)
      read(arg, *) test_id
  end if
  if (command_argument_count() >= 2) then
      call get_command_argument(2, arg)
      read(arg, *) N
  end if

  dt = dt_default
  t_max = 4.0_dp
  t = 0.0_dp
  step_count = 0

  if (test_id == 1 .or. test_id == 2) t_max = 1.0_dp
  if (test_id == 4) t_max = 10.0_dp  ! Longer simulation for multiple particles

  call allocate_particles(N)
  
  if (test_id == 4) then
     print *, "Running Simulation with N =", N
     ! Initialize multiple particles randomly
     call random_seed()  ! Initialize random seed
     do i = 1, N
        call random_number(pos(1, i))
        pos(1, i) = radius(1) + (Lx - 2*radius(1)) * pos(1, i)
        call random_number(pos(2, i))
        pos(2, i) = radius(1) + (Ly - 2*radius(1)) * pos(2, i)
        call random_number(pos(3, i))
        pos(3, i) = radius(1) + (Lz - 2*radius(1)) * pos(3, i)
        vel(1, i) = 0.0_dp
        vel(2, i) = 0.0_dp
        vel(3, i) = 0.0_dp
        mass(i) = 1.0_dp
        radius(i) = 0.1_dp
     end do
  else
     ! Common setup for single particle tests
     pos(1, 1) = 5.0_dp
     pos(2, 1) = 5.0_dp
     pos(3, 1) = 5.0_dp
     mass(1) = 1.0_dp
     radius(1) = 0.1_dp

     if (test_id == 1) then
        print *, "Running Test 1: Free Fall"
     else if (test_id == 2) then
        print *, "Running Test 2: Constant Velocity"
        gravity = 0.0_dp
        vel(1, 1) = 1.0_dp
     else if (test_id == 3) then
        print *, "Running Test 3: Particle Bounce"
        pos(3, 1) = 2.0_dp ! Drop from 2.0m instead of 5.0m
     end if
  end if

  open(newunit=IOU, file="results.csv")
  if (test_id == 4) then
     write(IOU, '("time,kinetic_energy")')
  else
     write(IOU, '("time,x_num,y_num,z_num,vz_num,z_ana,vz_ana,error_z")')
  end if

  ana_state = 0
  ana_t0 = 0.0_dp
  ana_z0 = pos(3,1)
  ana_v0 = 0.0_dp

  call cpu_time(start_time)  ! Start timing

  ! Main physical loop
  do while (t <= t_max)
     if (test_id == 3) then
        if (ana_state == 0) then
           dt_prime = t - ana_t0
           analytical_z = ana_z0 + ana_v0 * dt_prime - 0.5_dp * gravity * dt_prime**2
           analytical_vz = ana_v0 - gravity * dt_prime
           
           if (analytical_z <= 0.1_dp .and. analytical_vz < 0.0_dp) then
              dt_hit = (ana_v0 + sqrt(ana_v0**2 + 2.0_dp * gravity * (ana_z0 - 0.1_dp))) / gravity
              ana_t0 = ana_t0 + dt_hit
              ana_z0 = 0.1_dp
              ana_v0 = ana_v0 - gravity * dt_hit
              ana_state = 1
              dt_prime = t - ana_t0
           end if
        end if
        if (ana_state == 1) then
           dt_prime = t - ana_t0
           u_p = -mass(1) * gravity / k_n
           alpha = gamma_n / (2.0_dp * mass(1))
           omega_d = sqrt(k_n/mass(1) - alpha**2)
           A = -u_p
           B = (ana_v0 + alpha * A) / omega_d
           
           ana_u = u_p + exp(-alpha*dt_prime)*(A*cos(omega_d*dt_prime) + B*sin(omega_d*dt_prime))
           ana_v = -alpha*exp(-alpha*dt_prime)*(A*cos(omega_d*dt_prime) + B*sin(omega_d*dt_prime)) &
                   + exp(-alpha*dt_prime)*(-A*omega_d*sin(omega_d*dt_prime) + B*omega_d*cos(omega_d*dt_prime))
           analytical_z = 0.1_dp + ana_u
           analytical_vz = ana_v
           
           if (ana_u >= 0.0_dp .and. ana_v > 0.0_dp) then
              guess_t = dt_prime
              do iter = 1, 10
                 ana_u = u_p + exp(-alpha*guess_t)*(A*cos(omega_d*guess_t) + B*sin(omega_d*guess_t))
                 ana_v = -alpha*exp(-alpha*guess_t)*(A*cos(omega_d*guess_t) + B*sin(omega_d*guess_t)) &
                         + exp(-alpha*guess_t)*(-A*omega_d*sin(omega_d*guess_t) + B*omega_d*cos(omega_d*guess_t))
                 guess_t = guess_t - ana_u / ana_v
              end do
              ana_t0 = ana_t0 + guess_t
              ana_z0 = 0.1_dp
              ana_v0 = ana_v
              ana_state = 0
              dt_prime = t - ana_t0
              analytical_z = ana_z0 + ana_v0 * dt_prime - 0.5_dp * gravity * dt_prime**2
              analytical_vz = ana_v0 - gravity * dt_prime
           end if
        end if
     end if

     if (mod(step_count, 100) == 0) then
        if (test_id == 4) then
           KE = 0.0_dp
           do i = 1, N
              KE = KE + 0.5_dp * mass(i) * (vel(1,i)**2 + vel(2,i)**2 + vel(3,i)**2)
           end do
           write(IOU, '(2(f12.6,","))') t, KE
           ! Write snapshots at specific times
           if (abs(t - 0.0_dp) < dt/2 .or. abs(t - 2.5_dp) < dt/2 .or. &
               abs(t - 5.0_dp) < dt/2 .or. abs(t - 7.5_dp) < dt/2 .or. &
               abs(t - 10.0_dp) < dt/2) then
              call write_csv("traj.csv", t)
           end if
        else
           if (test_id == 1) then
              analytical_z = 5.0_dp - 0.5_dp * gravity * t**2
              analytical_vz = -gravity * t
           else if (test_id == 2) then
              ! Travels across x, z is constant
              analytical_z = pos(3,1)
              analytical_vz = 0.0_dp
           end if
           
           error_z = abs(pos(3,1) - analytical_z)

           write(IOU, '(7(f12.6,","),f12.6)') t, pos(1:3,1), vel(3,1), analytical_z, analytical_vz, error_z
        end if
        
        ! Un-comment if full traj tracking is desired
        ! call write_csv("traj.csv", t)
     end if

     call do_timestep(dt)

     t = t + dt
     step_count = step_count + 1
  end do

  call cpu_time(end_time)  ! End timing
  print *, "Total runtime: ", end_time - start_time, " seconds"

  close(IOU)
  call deallocate_particles()
  print *, "Simulation finished successfully. Output in results.csv"
end program main
