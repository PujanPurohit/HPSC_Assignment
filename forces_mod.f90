module forces_mod
  use omp_lib
  use params_mod
  use particles_mod
  use neighbour_search_mod
  implicit none

  ! Metrics tracking for neighbour search comparison
  integer(kind=8) :: contact_pairs_examined = 0
  integer(kind=8) :: contact_pairs_collision = 0
  real(dp) :: time_search = 0.0_dp
  real(dp) :: time_force = 0.0_dp

contains

  subroutine zero_forces()
    if (allocated(force)) force = 0.0_dp
  end subroutine zero_forces

  subroutine add_gravity()
    integer :: i
    if (.not. allocated(force)) return
    ! gravity acts in -z direction (index 3)
    do i = 1, N_particles
       force(3, i) = force(3, i) - mass(i) * gravity
    end do
  end subroutine add_gravity

  subroutine compute_particle_contacts()
    integer :: i, j, thread_id, nthreads
    real(dp) :: r_ij(3), d_ij, delta_ij
    real(dp) :: v_rel(3), v_n_ij, F_n, F_c(3)
    real(dp), allocatable :: f_thread(:,:,:)

    if (N_particles < 2) return

    contact_pairs_examined = 0

    ! Get number of threads
    nthreads = 1
    !$omp parallel
    !$omp single
    nthreads = omp_get_num_threads()
    !$omp end single
    !$omp end parallel

    ! Allocate thread-local force buffers
    allocate(f_thread(3, N_particles, nthreads))
    f_thread = 0.0_dp

    ! Parallel loop with thread-local accumulation
    !$omp parallel do schedule(dynamic) private(j,r_ij,d_ij,delta_ij,v_rel,v_n_ij,F_n,F_c,thread_id)
    do i = 1, N_particles - 1
       thread_id = omp_get_thread_num() + 1  ! 1-indexed for Fortran
       
       do j = i + 1, N_particles
          !$omp atomic
          contact_pairs_examined = contact_pairs_examined + 1

          ! r_ij = x_j - x_i
          r_ij = pos(:, j) - pos(:, i)
          d_ij = sqrt(sum(r_ij**2))

          delta_ij = radius(i) + radius(j) - d_ij

          if (delta_ij > 0.0_dp) then
             !$omp atomic
             contact_pairs_collision = contact_pairs_collision + 1

             ! collision occurs
             ! normal relative velocity
             v_rel = vel(:, j) - vel(:, i)

             if (d_ij > 1.0e-12_dp) then
                v_n_ij = sum(v_rel * r_ij) / d_ij
                
                ! F_n = max(0, k_n * delta_ij - gamma_n * v_n_ij)
                F_n = max(0.0_dp, k_n * delta_ij - gamma_n * v_n_ij)

                ! F_c = F_n * (r_ij / d_ij) -- note: n_ij points from i to j
                F_c = F_n * (r_ij / d_ij)

                ! Accumulate forces in thread-local buffer
                f_thread(:, i, thread_id) = f_thread(:, i, thread_id) - F_c
                f_thread(:, j, thread_id) = f_thread(:, j, thread_id) + F_c
             end if
          end if
       end do
    end do
    !$omp end parallel do

    ! Combine thread-local forces into main force array
    !$omp parallel do
    do i = 1, N_particles
       do thread_id = 1, nthreads
          force(:, i) = force(:, i) + f_thread(:, i, thread_id)
       end do
    end do
    !$omp end parallel do

    deallocate(f_thread)
  end subroutine compute_particle_contacts

  subroutine compute_particle_contacts_neighbour_search()
    !! Optimized contact detection using cell-linked lists
    integer :: i, j, thread_id, nthreads, ix, iy, iz, nx, ny, nz
    integer :: i_start, j_start, i_particle, j_particle
    real(dp) :: r_ij(3), d_ij, delta_ij
    real(dp) :: v_rel(3), v_n_ij, F_n, F_c(3)
    real(dp), allocatable :: f_thread(:,:,:)
    real(dp) :: t_start, t_end

    if (N_particles < 2) return

    call cpu_time(t_start)

    ! Build cell lists
    call build_cell_lists()

    call cpu_time(t_end)
    time_search = t_end - t_start

    call cpu_time(t_start)

    contact_pairs_examined = 0
    contact_pairs_collision = 0

    ! Get number of threads
    nthreads = 1
    !$omp parallel
    !$omp single
    nthreads = omp_get_num_threads()
    !$omp end single
    !$omp end parallel

    ! Allocate thread-local force buffers
    allocate(f_thread(3, N_particles, nthreads))
    f_thread = 0.0_dp

    ! Parallel loop: for each particle, check against particles in same and adjacent cells
    !$omp parallel do schedule(dynamic) private(i_start,j_start,i_particle,j_particle, &
    !$omp   nx,ny,nz,r_ij,d_ij,delta_ij,v_rel,v_n_ij,F_n,F_c,thread_id)
    do ix = 1, n_cells_x
       do iy = 1, n_cells_y
          do iz = 1, n_cells_z
             thread_id = omp_get_thread_num() + 1

             ! Loop over particles in current cell
             i_start = cell_head(ix, iy, iz)
             do while (i_start > 0)
                i_particle = i_start
                
                ! Check against other particles in same cell (with j > i)
                j_start = cell_next(i_start)
                do while (j_start > 0)
                   j_particle = j_start
                   if (i_particle < j_particle) then
                      !$omp atomic
                      contact_pairs_examined = contact_pairs_examined + 1
                      
                      r_ij = pos(:, j_particle) - pos(:, i_particle)
                      d_ij = sqrt(sum(r_ij**2))
                      delta_ij = radius(i_particle) + radius(j_particle) - d_ij

                      if (delta_ij > 0.0_dp) then
                         !$omp atomic
                         contact_pairs_collision = contact_pairs_collision + 1
                         
                         v_rel = vel(:, j_particle) - vel(:, i_particle)
                         if (d_ij > 1.0e-12_dp) then
                            v_n_ij = sum(v_rel * r_ij) / d_ij
                            F_n = max(0.0_dp, k_n * delta_ij - gamma_n * v_n_ij)
                            F_c = F_n * (r_ij / d_ij)
                            f_thread(:, i_particle, thread_id) = f_thread(:, i_particle, thread_id) - F_c
                            f_thread(:, j_particle, thread_id) = f_thread(:, j_particle, thread_id) + F_c
                         end if
                      end if
                   end if
                   j_start = cell_next(j_start)
                end do
                
                ! Check against particles in adjacent cells
                do nx = max(1, ix-1), min(n_cells_x, ix+1)
                   do ny = max(1, iy-1), min(n_cells_y, iy+1)
                      do nz = max(1, iz-1), min(n_cells_z, iz+1)
                         ! Skip if it's the cell we already checked
                         if (nx == ix .and. ny == iy .and. nz == iz) cycle
                         
                         j_start = cell_head(nx, ny, nz)
                         do while (j_start > 0)
                            j_particle = j_start
                            if (i_particle < j_particle) then
                               !$omp atomic
                               contact_pairs_examined = contact_pairs_examined + 1
                               
                               r_ij = pos(:, j_particle) - pos(:, i_particle)
                               d_ij = sqrt(sum(r_ij**2))
                               delta_ij = radius(i_particle) + radius(j_particle) - d_ij

                               if (delta_ij > 0.0_dp) then
                                  !$omp atomic
                                  contact_pairs_collision = contact_pairs_collision + 1
                                  
                                  v_rel = vel(:, j_particle) - vel(:, i_particle)
                                  if (d_ij > 1.0e-12_dp) then
                                     v_n_ij = sum(v_rel * r_ij) / d_ij
                                     F_n = max(0.0_dp, k_n * delta_ij - gamma_n * v_n_ij)
                                     F_c = F_n * (r_ij / d_ij)
                                     f_thread(:, i_particle, thread_id) = f_thread(:, i_particle, thread_id) - F_c
                                     f_thread(:, j_particle, thread_id) = f_thread(:, j_particle, thread_id) + F_c
                                  end if
                               end if
                            end if
                            j_start = cell_next(j_start)
                         end do
                      end do
                   end do
                end do

                i_start = cell_next(i_start)
             end do
          end do
       end do
    end do
    !$omp end parallel do

    ! Combine thread-local forces into main force array
    !$omp parallel do
    do i = 1, N_particles
       do thread_id = 1, nthreads
          force(:, i) = force(:, i) + f_thread(:, i, thread_id)
       end do
    end do
    !$omp end parallel do

    deallocate(f_thread)

    call cpu_time(t_end)
    time_force = time_force + (t_end - t_start)

  end subroutine compute_particle_contacts_neighbour_search

  subroutine reset_metrics()
    contact_pairs_examined = 0
    contact_pairs_collision = 0
    time_search = 0.0_dp
    time_force = 0.0_dp
  end subroutine reset_metrics

  subroutine compute_wall_contacts()
    integer :: i
    real(dp) :: delta, F_n

    if (.not. allocated(force)) return

    !$omp parallel do private(delta,F_n)
    do i = 1, N_particles
       ! Bottom wall (z = 0)
       delta = radius(i) - pos(3, i)
       if (delta > 0.0_dp) then
          F_n = max(0.0_dp, k_n * delta - gamma_n * vel(3, i))
          force(3, i) = force(3, i) + F_n
       end if
       
       ! Top wall (z = Lz)
       delta = pos(3, i) + radius(i) - Lz
       if (delta > 0.0_dp) then
          F_n = max(0.0_dp, k_n * delta + gamma_n * vel(3, i))
          force(3, i) = force(3, i) - F_n
       end if

       ! x = 0
       delta = radius(i) - pos(1, i)
       if (delta > 0.0_dp) then
          F_n = max(0.0_dp, k_n * delta - gamma_n * vel(1, i))
          force(1, i) = force(1, i) + F_n
       end if
       ! x = Lx
       delta = pos(1, i) + radius(i) - Lx
       if (delta > 0.0_dp) then
          F_n = max(0.0_dp, k_n * delta + gamma_n * vel(1, i))
          force(1, i) = force(1, i) - F_n
       end if

       ! y = 0
       delta = radius(i) - pos(2, i)
       if (delta > 0.0_dp) then
          F_n = max(0.0_dp, k_n * delta - gamma_n * vel(2, i))
          force(2, i) = force(2, i) + F_n
       end if
       ! y = Ly
       delta = pos(2, i) + radius(i) - Ly
       if (delta > 0.0_dp) then
          F_n = max(0.0_dp, k_n * delta + gamma_n * vel(2, i))
          force(2, i) = force(2, i) - F_n
       end if
    end do
    !$omp end parallel do
  end subroutine compute_wall_contacts

end module forces_mod
