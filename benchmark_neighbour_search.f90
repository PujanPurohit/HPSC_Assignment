program benchmark_neighbour_search
  use params_mod
  use particles_mod
  use integrate_mod
  use io_mod
  use forces_mod
  use neighbour_search_mod
  implicit none

  integer :: N, test_idx, iter, max_iters
  real(dp) :: t, dt, t_max
  integer :: i, j
  real(dp) :: start_time, end_time
  real(dp) :: time_brute, time_neighbour, speedup
  integer(kind=8) :: pairs_brute, pairs_neighbour, pairs_collision_brute
  real(dp) :: max_force_diff, force_diff
  real(dp), allocatable :: force_brute(:,:), force_neighbour(:,:)
  integer :: num_tests
  integer :: particle_counts(7)
  character(len=256) :: benchmark_file

  ! Test configurations: N values to test
  particle_counts = [10, 50, 100, 200, 500, 1000, 2000]
  num_tests = size(particle_counts)

  ! Open benchmark results file
  open(unit=10, file="benchmark_results.csv", status="replace")
  write(10, '("N,time_brute_s,time_neighbour_s,speedup,pairs_brute,pairs_neighbour,pairs_collision,max_force_diff,cell_grid")')

  do test_idx = 1, num_tests
     N = particle_counts(test_idx)
     print *, "=== Benchmark for N =", N, "==="

     dt = dt_default
     t_max = 0.05_dp  ! Shorter simulation
     max_iters = int(t_max / dt)

     call allocate_particles(N)

     ! Initialize particles randomly
     call random_seed()
     do i = 1, N
        call random_number(pos(1, i))
        pos(1, i) = 0.2_dp + (Lx - 0.4_dp) * pos(1, i)
        call random_number(pos(2, i))
        pos(2, i) = 0.2_dp + (Ly - 0.4_dp) * pos(2, i)
        call random_number(pos(3, i))
        pos(3, i) = 0.2_dp + (Lz - 0.4_dp) * pos(3, i)
        vel(1, i) = 0.0_dp
        vel(2, i) = 0.0_dp
        vel(3, i) = 0.0_dp
        mass(i) = 1.0_dp
        radius(i) = 0.1_dp
     end do

     ! Initialize neighbour search grid
     call init_neighbour_search(N)

     ! Allocate force buffers for comparison
     allocate(force_brute(3, N))
     allocate(force_neighbour(3, N))

     ! ============ TEST 1: Brute Force Method ============
     print *, "Running brute-force method..."
     call reset_metrics()
     call cpu_time(start_time)

     do iter = 1, max_iters
        call zero_forces()
        call add_gravity()
        call compute_particle_contacts()
        call compute_wall_contacts()
        do i = 1, N
           vel(:, i) = vel(:, i) + (force(:, i) / mass(i)) * dt
           pos(:, i) = pos(:, i) + vel(:, i) * dt
        end do
     end do

     call cpu_time(end_time)
     time_brute = end_time - start_time
     pairs_brute = contact_pairs_examined
     pairs_collision_brute = contact_pairs_collision

     ! Store forces
     force_brute = force

     ! Reset for next test
     call deallocate_particles()
     call allocate_particles(N)

     ! Reinitialize particles to same state
     call random_seed()
     do i = 1, N
        call random_number(pos(1, i))
        pos(1, i) = 0.2_dp + (Lx - 0.4_dp) * pos(1, i)
        call random_number(pos(2, i))
        pos(2, i) = 0.2_dp + (Ly - 0.4_dp) * pos(2, i)
        call random_number(pos(3, i))
        pos(3, i) = 0.2_dp + (Lz - 0.4_dp) * pos(3, i)
        vel(1, i) = 0.0_dp
        vel(2, i) = 0.0_dp
        vel(3, i) = 0.0_dp
        mass(i) = 1.0_dp
        radius(i) = 0.1_dp
     end do

     ! ============ TEST 2: Neighbour Search Method ============
     print *, "Running neighbour-search method..."
     call reset_metrics()
     call cpu_time(start_time)

     do iter = 1, max_iters
        call zero_forces()
        call add_gravity()
        call compute_particle_contacts_neighbour_search()
        call compute_wall_contacts()
        do i = 1, N
           vel(:, i) = vel(:, i) + (force(:, i) / mass(i)) * dt
           pos(:, i) = pos(:, i) + vel(:, i) * dt
        end do
     end do

     call cpu_time(end_time)
     time_neighbour = end_time - start_time
     pairs_neighbour = contact_pairs_examined

     ! Store forces
     force_neighbour = force

     ! ============ VERIFICATION ============
     max_force_diff = 0.0_dp
     do i = 1, N
        do j = 1, 3
           force_diff = abs(force_brute(j, i) - force_neighbour(j, i))
           if (force_diff > max_force_diff) then
              max_force_diff = force_diff
           end if
        end do
     end do

     ! Calculate speedup
     if (time_neighbour > 0.0_dp) then
        speedup = time_brute / time_neighbour
     else
        speedup = 0.0_dp
     end if

     ! Output results
     write(10, '(I6,",",F12.6,",",F12.6,",",F10.4,",",I12,",",I12,",",I12,",",E12.4,",",I4,"x",I1,"x",I1)') &
        N, time_brute, time_neighbour, speedup, pairs_brute, pairs_neighbour, pairs_collision_brute, &
        max_force_diff, n_cells_x, n_cells_y, n_cells_z

     print *, "  Time brute-force:", time_brute, "s"
     print *, "  Time neighbour:", time_neighbour, "s"
     print *, "  Speedup:", speedup, "x"
     print *, "  Pairs examined (brute):", pairs_brute
     print *, "  Pairs examined (neighbour):", pairs_neighbour
     print *, "  Pair reduction:", 100.0_dp * (1.0_dp - real(pairs_neighbour) / real(pairs_brute)), "%"
     print *, "  Max force difference:", max_force_diff
     print *, "  Cell grid:", n_cells_x, "x", n_cells_y, "x", n_cells_z
     print *, ""

     ! Cleanup
     call cleanup_neighbour_search()
     call deallocate_particles()
     deallocate(force_brute, force_neighbour)

  end do

  close(10)
  print *, "Benchmark complete. Results saved to benchmark_results.csv"

end program benchmark_neighbour_search
