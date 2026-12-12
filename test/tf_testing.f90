! Test helpers: read the Python reference files of python/ref_all.py (data/ref/<name>.txt,
! 'nrows ncols' then the rows) and compare arrays with a mixed absolute / relative tolerance;
! NaN must match NaN.
module tf_testing
use qis_kinds, only: dp, nan, is_nan, pos_inf, neg_inf
use qis_timeseries, only: tseries, read_csv
implicit none
private
public :: ref, check, check_scalar, check_true, report, load_prices, load_benchmarks, &
   load_costs, n_fail

integer, save :: n_fail = 0, n_check = 0

interface check
   module procedure check_2d, check_1d
end interface check

contains

function ref(name) result(a)
character(len=*), intent(in) :: name
real(dp), allocatable :: a(:, :)
integer :: iu, nr, nc, i, j, ios, p0, p1
character(len=:), allocatable :: line
character(len=64) :: tok
open (newunit=iu, file='data/ref/'//name//'.txt', status='old', action='read', iostat=ios)
if (ios /= 0) then
   write (*, '(a)') 'missing reference file data/ref/'//name//'.txt (run python/ref_all.py)'
   error stop 1
end if
read (iu, *) nr, nc
allocate (a(nr, nc))
do i = 1, nr
   call read_line(iu, line)
   p0 = 1
   do j = 1, nc
      do while (line(p0:p0) == ' ')
         p0 = p0 + 1
      end do
      p1 = index(line(p0:), ' ')
      if (p1 == 0) then
         tok = line(p0:)
      else
         tok = line(p0:p0 + p1 - 2)
      end if
      select case (trim(tok))
      case ('nan')
         a(i, j) = nan()
      case ('inf')
         a(i, j) = pos_inf()
      case ('-inf')
         a(i, j) = neg_inf()
      case default
         read (tok, *) a(i, j)
      end select
      if (p1 == 0) then
         p0 = len(line) + 1
      else
         p0 = p0 + p1
      end if
   end do
end do
close (iu)
end function ref

subroutine read_line(iu, line)
integer, intent(in) :: iu
character(len=:), allocatable, intent(out) :: line
character(len=4096) :: buf
integer :: ios, sz
line = ''
do
   read (iu, '(a)', advance='no', iostat=ios, size=sz) buf
   line = line//buf(1:sz)
   if (ios /= 0) exit
end do
end subroutine read_line

subroutine check_2d(name, actual, expected, tol)
character(len=*), intent(in) :: name
real(dp), intent(in) :: actual(:, :), expected(:, :)
real(dp), intent(in), optional :: tol
real(dp) :: t, err, worst
integer :: i, j, bad, wi, wj
t = 1.0e-10_dp; if (present(tol)) t = tol
n_check = n_check + 1
if (any(shape(actual) /= shape(expected))) then
   write (*, '(a, 4(1x, i0))') 'FAIL '//name//': shape', shape(actual), shape(expected)
   n_fail = n_fail + 1
   return
end if
bad = 0
worst = 0.0_dp
wi = 0; wj = 0
do j = 1, size(actual, 2)
   do i = 1, size(actual, 1)
      if (is_nan(expected(i, j)) .or. is_nan(actual(i, j))) then
         if (is_nan(expected(i, j)) .neqv. is_nan(actual(i, j))) then
            bad = bad + 1
            if (wi == 0) then
               wi = i; wj = j; worst = huge(1.0_dp)
            end if
         end if
         cycle
      end if
      if (expected(i, j) == actual(i, j)) cycle
      err = abs(actual(i, j) - expected(i, j))/(1.0_dp + abs(expected(i, j)))
      if (err > t) bad = bad + 1
      if (err > worst .and. worst < huge(1.0_dp)) then
         worst = err; wi = i; wj = j
      end if
   end do
end do
if (bad > 0) then
   write (*, '(a, i0, a, es10.3, a, 2(i0, a), 2es24.16)') 'FAIL '//name//': ', bad, &
      ' mismatches, worst ', worst, ' at (', wi, ',', wj, ')', actual(wi, wj), expected(wi, wj)
   n_fail = n_fail + 1
else
   write (*, '(a, es9.2, a)') 'ok   '//name//' (max rel err ', worst, ')'
end if
end subroutine check_2d

subroutine check_1d(name, actual, expected, tol)
character(len=*), intent(in) :: name
real(dp), intent(in) :: actual(:), expected(:)
real(dp), intent(in), optional :: tol
call check_2d(name, reshape(actual, [size(actual), 1]), reshape(expected, [size(expected), 1]), tol)
end subroutine check_1d

subroutine check_scalar(name, actual, expected, tol)
character(len=*), intent(in) :: name
real(dp), intent(in) :: actual, expected
real(dp), intent(in), optional :: tol
call check_2d(name, reshape([actual], [1, 1]), reshape([expected], [1, 1]), tol)
end subroutine check_scalar

subroutine check_true(name, cond)
character(len=*), intent(in) :: name
logical, intent(in) :: cond
n_check = n_check + 1
if (cond) then
   write (*, '(a)') 'ok   '//name
else
   write (*, '(a)') 'FAIL '//name
   n_fail = n_fail + 1
end if
end subroutine check_true

subroutine report(test_name)
character(len=*), intent(in) :: test_name
if (n_fail > 0) then
   write (*, '(a, i0, a, i0, a)') test_name//': ', n_fail, ' of ', n_check, ' checks FAILED'
   error stop 1
end if
write (*, '(a, i0, a)') test_name//': all ', n_check, ' checks passed'
end subroutine report

function load_prices() result(ts)
type(tseries) :: ts
ts = read_csv('data/prices.csv')
end function load_prices

function load_benchmarks() result(ts)
type(tseries) :: ts
ts = read_csv('data/benchmarks.csv')
end function load_benchmarks

function load_costs() result(ts)
type(tseries) :: ts
ts = read_csv('data/volume_costs.csv')
end function load_costs

end module tf_testing
