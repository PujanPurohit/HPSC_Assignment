module io_mod
  use params_mod
  use particles_mod
  implicit none

contains

  subroutine write_csv(filename, t)
    character(len=*), intent(in) :: filename
    real(dp), intent(in) :: t
    integer :: i, u
    logical :: ex

    inquire(file=filename, exist=ex)
    open(newunit=u, file=filename, position="append")
    if (.not. ex) then
       write(u, '("time,id,x,y,z,vx,vy,vz")')
    end if

    do i = 1, N_particles
       write(u, '(f12.6,",",i5,",",6(f12.6,","))') &
            t, i, pos(1:3, i), vel(1:3, i)
    end do
    close(u)
  end subroutine write_csv

end module io_mod
