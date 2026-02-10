! io_input.F90
#include "constants.h"
module io_input
  use mpi
  use Grid_data
  implicit none
contains

  subroutine read_and_broadcast_input(filename, NB, NC, ierr)
    character(*), intent(in) :: filename
    integer,      intent(out):: NB, NC, ierr
    integer :: u, d, bcL, bcH
    character(len=256) :: tokL, tokH
    integer :: ierr_mpi

    ierr = 0

    if (gr_mype == 0) then
      open(newunit=u, file=filename, status='old', action='read', iostat=ierr)
      if (ierr /= 0) then
        write(*,*) 'Rank 0: cannot open ', trim(filename), ' iostat=', ierr
      else
        read(u,*,iostat=ierr) NDIM
        if (ierr==0 .and. (NDIM<2 .or. NDIM>MDIM)) then
          write(*,*) 'Invalid NDIM=', NDIM; ierr = 1
        end if

        if (ierr==0) then
          do d=1, NDIM
            read(u,*,iostat=ierr) gr_globalDomain(LOW,d), gr_globalDomain(HIGH,d)
            if (ierr/=0) exit
            if (gr_globalDomain(LOW,d) >= gr_globalDomain(HIGH,d)) then
              write(*,*) 'Invalid bounds on axis ', d; ierr = 2; exit
            end if
          end do
        end if

        if (ierr==0) then
          read(u,*,iostat=ierr) NB
          if (ierr/=0 .or. NB<1) then
            write(*,*) 'Invalid NB'; ierr = 3
          end if
        end if

        if (ierr==0) then
          read(u,*,iostat=ierr) NC
          if (ierr/=0 .or. NC<1) then
            write(*,*) 'Invalid NC'; ierr = 4
          end if
        end if

        if (ierr==0) then
          do d=1, NDIM
            read(u,*,iostat=ierr) tokL, tokH
            if (ierr/=0) exit
            call upcase(tokL); call upcase(tokH)
            bcL = str_to_bc(tokL); bcH = str_to_bc(tokH)
            if (bcL==-1 .or. bcH==-1) then
              write(*,*) 'Invalid BC on axis ', d, ': ', trim(tokL),' ',trim(tokH)
              ierr = 5; exit
            end if
            gr_domainBC(LOW,d)  = bcL
            gr_domainBC(HIGH,d) = bcH
          end do
        end if

        close(u)
      end if

      ! Defaults for unused axes
      do d = NDIM+1, MDIM
        gr_globalDomain(LOW,d) = 0.0
        gr_globalDomain(HIGH,d) = 0.0
        gr_domainBC(LOW,d)  = REFLECTIVE
        gr_domainBC(HIGH,d) = REFLECTIVE
      end do
    end if

    call MPI_Bcast(ierr, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr_mpi)
    if (ierr /= 0) return

    call MPI_Bcast(NDIM, 1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(NB,   1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(NC,   1, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(gr_globalDomain, 2*MDIM, MPI_REAL,    0, MPI_COMM_WORLD, ierr_mpi)
    call MPI_Bcast(gr_domainBC,     2*MDIM, MPI_INTEGER, 0, MPI_COMM_WORLD, ierr_mpi)

  contains
    subroutine upcase(s)
      character(*), intent(inout) :: s
      integer :: i, ich
      do i = 1, len_trim(s)
        ich = iachar(s(i:i))
        if (ich>=iachar('a') .and. ich<=iachar('z')) s(i:i) = achar(ich-32)
      end do
    end subroutine upcase

    integer function str_to_bc(s)
      character(*), intent(in) :: s
      select case (trim(s))
      case ('PERIODIC');   str_to_bc = PERIODIC
      case ('REFLECTIVE'); str_to_bc = REFLECTIVE
      case ('OUTFLOW');    str_to_bc = OUTFLOW
      case default;        str_to_bc = -1
      end select
    end function str_to_bc
  end subroutine read_and_broadcast_input

end module io_input
