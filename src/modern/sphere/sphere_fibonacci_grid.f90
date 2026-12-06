!> sphere_fibonacci_grid — Modern Fortran 2018
!>
!> Modernized from John Burkardt's original (licence per routine header: MIT, or GNU LGPL where still marked).
!> Standalone routines (no module wrapping) for clean C symbol names.

subroutine sphere_fibonacci_grid_display ( ng, xg, prefix )

!*****************************************************************************80
!
!! SPHERE_FIBONACCI_GRID_DISPLAY displays sphere points on a Fibonacci spiral.
!
!  Licensing:
!
!    This code is distributed under the MIT license.
!
!  Modified:
!
!    10 May 2015
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Input, integer NG, the number of points.
!
!    Input, double precision XG(3,NG), the Fibonacci spiral points.
!
!    Input, character ( len = * ) PREFIX, a prefix for the filenames.
!
  implicit none

  integer ng

  character ( len = 255 ) command_filename
  integer command_unit
  character ( len = 255 ) data_filename
  integer data_unit
  integer j
  character ( len = 255 ) plot_filename
  character ( len = * ) prefix
  double precision xg(3,ng)
!
!  Create graphics data files.
!
  call get_unit ( data_unit )
  data_filename = trim ( prefix ) // '_data.txt'
  open ( unit = data_unit, file = data_filename, status = 'replace' )
  do j = 1, ng
    write ( data_unit, '(2x,g14.6,2x,g14.6,2x,g14.6)' ) xg(1:3,j)
  end do
  close ( unit = data_unit )
  write ( *, '(a)' ) ' '
  write ( *, '(a)' ) '  Created data file "' // trim ( data_filename ) // '".'
!
!  Create graphics command file.
!
  call get_unit ( command_unit )
  command_filename = trim ( prefix ) // '_commands.txt'
  open ( unit = command_unit, file = command_filename, status = 'replace' )
  write ( command_unit, '(a)' ) '# ' // trim ( command_filename )
  write ( command_unit, '(a)' ) '#'
  write ( command_unit, '(a)' ) '# Usage:'
  write ( command_unit, '(a)' ) '#  gnuplot < ' // trim ( command_filename )
  write ( command_unit, '(a)' ) '#'
  write ( command_unit, '(a)' ) 'set term png'
  plot_filename = trim ( prefix ) // '.png'
  write ( command_unit, '(a)' ) 'set output "' // trim ( plot_filename ) // '"'
  write ( command_unit, '(a)' ) 'set xlabel "<--- X --->"'
  write ( command_unit, '(a)' ) 'set ylabel "<--- Y --->"'
  write ( command_unit, '(a)' ) 'set zlabel "<--- Z --->"'
  write ( command_unit, '(a)' ) 'set title "' // trim ( prefix ) // '"'
  write ( command_unit, '(a)' ) 'set grid'
  write ( command_unit, '(a)' ) 'set key off'
  write ( command_unit, '(a)' ) 'set style data points'
  write ( command_unit, '(a)' ) 'set timestamp'
  write ( command_unit, '(a)' ) 'set view equal xyz'
  write ( command_unit, '(a)' ) 'splot "' // trim ( data_filename ) // '"'
  write ( command_unit, '(a)' ) 'quit'
  close ( unit = command_unit )

  write ( *, '(a)' ) &
    '  Created command file "' // trim ( command_filename ) // '".'
end

subroutine sphere_fibonacci_grid_points ( ng, xyz )

!*****************************************************************************80
!
!! SPHERE_FIBONACCI_GRID_POINTS computes sphere points on a Fibonacci spiral.
!
!  Licensing:
!
!    This code is distributed under the MIT license.
!
!  Modified:
!
!    21 October 2013
!
!  Author:
!
!    John Burkardt
!
!  Reference:
!
!    Richard Swinbank, James Purser,
!    Fibonacci grids: A novel approach to global modelling,
!    Quarterly Journal of the Royal Meteorological Society,
!    Volume 132, Number 619, July 2006 Part B, pages 1769-1793.
!
!  Parameters:
!
!    Input, integer NG, the number of points.
!
!    Output, double precision XYZ(3,NG), the Fibonacci spiral points.
!
  implicit none

  integer ng

  double precision cphi
  integer i
  double precision i_r8
  integer j
  double precision ng_r8
  double precision r8_phi
  double precision , parameter :: r8_pi = 3.141592653589793D+00
  double precision sphi
  double precision theta
  double precision xyz(3,ng)

  r8_phi = ( 1.0D+00 + sqrt ( 5.0D+00 ) ) / 2.0D+00
  ng_r8 = dble ( ng )

  do j = 1, ng
    i_r8 = dble ( - ng - 1 + 2 * j )
    theta = 2.0D+00 * r8_pi * i_r8 / r8_phi
    sphi = i_r8 / ng_r8
    cphi = sqrt ( ( ng_r8 + i_r8 ) * ( ng_r8 - i_r8 ) ) / ng_r8
    xyz(1,j) = cphi * sin ( theta )
    xyz(2,j) = cphi * cos ( theta )
    xyz(3,j) = sphi
  end do
end

subroutine get_unit ( iunit )

!*****************************************************************************80
!
!! GET_UNIT returns a free FORTRAN unit number.
!
!  Discussion:
!
!    A "free" FORTRAN unit number is a value between 1 and 99 which
!    is not currently associated with an I/O device.  A free FORTRAN unit
!    number is needed in order to open a file with the OPEN command.
!
!    If IUNIT = 0, then no free FORTRAN unit could be found, although
!    all 99 units were checked (except for units 5, 6 and 9, which
!    are commonly reserved for console I/O).
!
!    Otherwise, IUNIT is a value between 1 and 99, representing a
!    free FORTRAN unit.  Note that GET_UNIT assumes that units 5 and 6
!    are special, and will never return those values.
!
!  Licensing:
!
!    This code is distributed under the MIT license.
!
!  Modified:
!
!    26 October 2008
!
!  Author:
!
!    John Burkardt
!
!  Parameters:
!
!    Output, integer IUNIT, the free unit number.
!
  implicit none

  integer i
  integer ios
  integer iunit
  logical lopen

  iunit = 0

  do i = 1, 99

    if ( i /= 5 .and. i /= 6 .and. i /= 9 ) then

      inquire ( unit = i, opened = lopen, iostat = ios )

      if ( ios == 0 ) then
        if ( .not. lopen ) then
          iunit = i
          return
        end if
      end if

    end if

  end do
end
