! validate_r8tris2_quiet.f90 — R8TRIS2 reports bad input without printing or stopping
!
! Mirrors forGeo ed49aa9 into src/modern. Both copies of R8TRIS2
! (triangulation/geompack.f90, triangulation/triangulation.f90) printed
! "R8TRIS2 - Fatal error!" to stdout on collinear or duplicate points, and the
! triangulation.f90 copy then hit STOP, which exits the host process. Both now
! return 0 triangles. src/original is the pristine reference and keeps the old
! behaviour, so this test runs against the modern tree only (run_tests.sh step 3).
!
! This program writes only to stderr, so any byte on stdout came from R8TRIS2.
! Exit code 0 = all pass, 1 = at least one failure.
program validate_r8tris2_quiet
  implicit none
  integer :: fails
  fails = 0
  ! Four points on a line: no triangle exists.
  call check('collinear', [0d0,0d0, 1d0,0d0, 2d0,0d0, 3d0,0d0], 0)
  ! A repeated point.
  call check('duplicate', [0d0,0d0, 1d0,0d0, 1d0,0d0, 0d0,1d0], 0)
  ! Unit square: the success path still works.
  call check('square', [0d0,0d0, 1d0,0d0, 1d0,1d0, 0d0,1d0], 2)
  if (fails /= 0) then
    write(0,'(i0,a)') fails, ' FAILED'
    stop 1
  end if
  write(0,'(a)') 'R8TRIS2 quiet: PASS'
contains
  subroutine check(name, xy, want)
    character(*), intent(in) :: name
    double precision, intent(in) :: xy(8)
    integer, intent(in) :: want
    double precision :: p(2,4)
    integer :: tn, tnode(3,8), tnbr(3,8)
    p = reshape(xy, [2,4])
    tn = -7
    call r8tris2(4, p, tn, tnode, tnbr)
    if (tn /= want) then
      write(0,'(3a,i0,a,i0)') '  FAIL ', name, ': triangles ', tn, ', want ', want
      fails = fails + 1
    end if
  end subroutine
end program

! Stubs for what geompack.o / triangulation.o reference outside R8TRIS2, so the
! test links against one object alone (with geometry.o and sphere_quad.o the
! link fails on duplicate helpers). The modern tree defines no
! *_transpose_print at all. If R8TRIS2 ever called one of these, the square
! case would come out wrong.
integer function get_unit ( )
  get_unit = 0
end function
double precision function arc_cosine ( c )
  double precision :: c
  arc_cosine = 0d0
end function
subroutine i4mat_transpose_print ( m, n, a, title )
  integer :: m, n, a(m,n)
  character(*) :: title
end subroutine
subroutine r8mat_transpose_print ( m, n, a, title )
  integer :: m, n
  double precision :: a(m,n)
  character(*) :: title
end subroutine
