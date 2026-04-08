module neighbour_search_mod
  use params_mod
  use particles_mod
  implicit none

  ! Cell grid parameters
  integer :: n_cells_x = 0, n_cells_y = 0, n_cells_z = 0
  real(dp) :: cell_size = 0.0_dp
  
  ! Linked list for particles in each cell
  integer, allocatable :: cell_head(:,:,:)    ! Head index for each cell
  integer, allocatable :: cell_next(:)        ! Next particle in linked list
  integer, allocatable :: cell_id(:,:)        ! (i,j,k) cell indices for each particle

contains

  subroutine init_neighbour_search(N)
    integer, intent(in) :: N
    
    ! Set cell size to twice the maximum particle radius (assume 0.1)
    ! This ensures particles can collide only with adjacent cells
    cell_size = 0.5_dp  ! 0.5 m per cell
    
    n_cells_x = int(Lx / cell_size) + 1
    n_cells_y = int(Ly / cell_size) + 1
    n_cells_z = int(Lz / cell_size) + 1
    
    allocate(cell_head(n_cells_x, n_cells_y, n_cells_z))
    allocate(cell_next(N))
    allocate(cell_id(3, N))
    
    cell_head = 0
    cell_next = 0
    cell_id = 0
  end subroutine init_neighbour_search

  subroutine build_cell_lists()
    integer :: i, ix, iy, iz
    
    ! Reset cell lists
    cell_head = 0
    cell_next = 0
    
    ! Assign particles to cells
    do i = 1, N_particles
       ! Compute cell indices
       ix = max(1, min(n_cells_x, int(pos(1, i) / cell_size) + 1))
       iy = max(1, min(n_cells_y, int(pos(2, i) / cell_size) + 1))
       iz = max(1, min(n_cells_z, int(pos(3, i) / cell_size) + 1))
       
       cell_id(1, i) = ix
       cell_id(2, i) = iy
       cell_id(3, i) = iz
       
       ! Add particle to front of cell list
       cell_next(i) = cell_head(ix, iy, iz)
       cell_head(ix, iy, iz) = i
    end do
  end subroutine build_cell_lists

  subroutine cleanup_neighbour_search()
    if (allocated(cell_head)) deallocate(cell_head)
    if (allocated(cell_next)) deallocate(cell_next)
    if (allocated(cell_id)) deallocate(cell_id)
  end subroutine cleanup_neighbour_search

  function get_cell_index(ix, iy, iz) result(valid)
    integer, intent(in) :: ix, iy, iz
    logical :: valid
    valid = (ix >= 1 .and. ix <= n_cells_x .and. &
             iy >= 1 .and. iy <= n_cells_y .and. &
             iz >= 1 .and. iz <= n_cells_z)
  end function get_cell_index

end module neighbour_search_mod
