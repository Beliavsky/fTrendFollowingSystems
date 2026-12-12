! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! Small array helpers standing in for the pandas / numpy calls of the Python code: forward
! fill, qis.to_returns without resampling, NaN-skipping moments, pandas rolling means and
! the row map of reindex(method='ffill').
module tf_utils
use qis_kinds, only: dp, nan, is_nan, is_finite, qis_error
implicit none
private
public :: ffill, to_returns_np, nanmean_col, nanstd_col, nansum_rows, first_finite_values, &
   rolling_mean, rolling_mean_abs_diff, ffill_row_map, take_rows_ffill, linspace, &
   int_to_str, real_to_str, nan_to_zero

contains

function ffill(x) result(y)
! DataFrame.ffill(): each NaN takes the last finite value above it (leading NaNs stay)
real(dp), intent(in) :: x(:, :)
real(dp) :: y(size(x, 1), size(x, 2))
integer :: i, j
y = x
do j = 1, size(x, 2)
   do i = 2, size(x, 1)
      if (is_nan(y(i, j))) y(i, j) = y(i - 1, j)
   end do
end do
end function ffill

function to_returns_np(prices, is_log_returns, is_first_zero) result(r)
! qis.to_returns(prices, is_log_returns, is_first_zero) with freq=None: prices are forward
! filled first (ffill_nans=True); a return needs finite positive prices at both ends, else NaN;
! the first row is NaN unless is_first_zero sets each column's first finite return to zero
real(dp), intent(in) :: prices(:, :)
logical, intent(in), optional :: is_log_returns, is_first_zero
real(dp) :: r(size(prices, 1), size(prices, 2))
real(dp) :: p(size(prices, 1), size(prices, 2))
logical :: lg, fz
integer :: i, j
lg = .false.
if (present(is_log_returns)) lg = is_log_returns
fz = .false.
if (present(is_first_zero)) fz = is_first_zero
p = ffill(prices)
r = nan()
do j = 1, size(p, 2)
   do i = 2, size(p, 1)
      if (is_finite(p(i, j)) .and. is_finite(p(i - 1, j))) then
         if (p(i, j) > 0.0_dp .and. p(i - 1, j) > 0.0_dp) then
            if (lg) then
               r(i, j) = log(p(i, j)) - log(p(i - 1, j))
            else
               r(i, j) = p(i, j)/p(i - 1, j) - 1.0_dp
            end if
         end if
      end if
   end do
   if (fz) then
      do i = 1, size(p, 1)
         if (is_finite(r(i, j))) then
            r(i, j) = 0.0_dp
            exit
         end if
      end do
   end if
end do
end function to_returns_np

function nanmean_col(x) result(m)
! column means skipping NaN (pandas mean); NaN for an all-missing column
real(dp), intent(in) :: x(:, :)
real(dp) :: m(size(x, 2))
integer :: j, n
do j = 1, size(x, 2)
   n = count(.not. is_nan(x(:, j)))
   if (n > 0) then
      m(j) = sum(x(:, j), mask=.not. is_nan(x(:, j)))/n
   else
      m(j) = nan()
   end if
end do
end function nanmean_col

function nanstd_col(x, ddof) result(s)
! column standard deviations skipping NaN (pandas std, ddof default 1)
real(dp), intent(in) :: x(:, :)
integer, intent(in), optional :: ddof
real(dp) :: s(size(x, 2))
integer :: j, n, dd
real(dp) :: m
dd = 1
if (present(ddof)) dd = ddof
do j = 1, size(x, 2)
   n = count(.not. is_nan(x(:, j)))
   if (n > dd) then
      m = sum(x(:, j), mask=.not. is_nan(x(:, j)))/n
      s(j) = sqrt(sum((x(:, j) - m)**2, mask=.not. is_nan(x(:, j)))/(n - dd))
   else
      s(j) = nan()
   end if
end do
end function nanstd_col

function nansum_rows(x) result(s)
! np.nansum(x, axis=1): zero for an all-NaN row
real(dp), intent(in) :: x(:, :)
real(dp) :: s(size(x, 1))
integer :: i
do i = 1, size(x, 1)
   s(i) = sum(x(i, :), mask=.not. is_nan(x(i, :)))
end do
end function nansum_rows

function first_finite_values(x) result(v)
! qis get_first_nonnan_values: first non-NaN value of each column (NaN if none)
real(dp), intent(in) :: x(:, :)
real(dp) :: v(size(x, 2))
integer :: i, j
v = nan()
do j = 1, size(x, 2)
   do i = 1, size(x, 1)
      if (.not. is_nan(x(i, j))) then
         v(j) = x(i, j)
         exit
      end if
   end do
end do
end function first_finite_values

function rolling_mean(x, window, min_periods) result(m)
! DataFrame.rolling(window, min_periods).mean(): mean of the non-NaN values in the trailing
! window of `window` rows when at least min_periods (default window) are present, else NaN
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: window
integer, intent(in), optional :: min_periods
real(dp) :: m(size(x, 1), size(x, 2))
integer :: i, j, mp, lo, n
mp = window
if (present(min_periods)) mp = min_periods
if (window < 1) call qis_error('rolling_mean: window must be positive')
do j = 1, size(x, 2)
   do i = 1, size(x, 1)
      lo = max(1, i - window + 1)
      n = count(.not. is_nan(x(lo:i, j)))
      if (n >= mp .and. n > 0) then
         m(i, j) = sum(x(lo:i, j), mask=.not. is_nan(x(lo:i, j)))/n
      else
         m(i, j) = nan()
      end if
   end do
end do
end function rolling_mean

function rolling_mean_abs_diff(prices, window, min_periods) result(m)
! np.abs(prices.diff(1)).rolling(window, min_periods).mean(): the average true range proxy
real(dp), intent(in) :: prices(:, :)
integer, intent(in) :: window, min_periods
real(dp) :: m(size(prices, 1), size(prices, 2))
real(dp) :: d(size(prices, 1), size(prices, 2))
d(1, :) = nan()
d(2:, :) = abs(prices(2:, :) - prices(:size(prices, 1) - 1, :))
m = rolling_mean(d, window, min_periods)
end function rolling_mean_abs_diff

function ffill_row_map(sampled_rows, nrows) result(map)
! row map of reindex(index=daily, method='ffill') from a sampled subset of the daily rows:
! map(i) is the last sampled position whose row is <= i, 0 before the first sampled row
integer, intent(in) :: sampled_rows(:), nrows
integer :: map(nrows)
integer :: i, k
k = 0
do i = 1, nrows
   do while (k < size(sampled_rows))
      if (sampled_rows(k + 1) > i) exit
      k = k + 1
   end do
   map(i) = k
end do
end function ffill_row_map

function take_rows_ffill(x, map) result(y)
! rows of x selected by an ffill row map (NaN where map is 0)
real(dp), intent(in) :: x(:, :)
integer, intent(in) :: map(:)
real(dp) :: y(size(map), size(x, 2))
integer :: i
do i = 1, size(map)
   if (map(i) > 0) then
      y(i, :) = x(map(i), :)
   else
      y(i, :) = nan()
   end if
end do
end function take_rows_ffill

function linspace(a, b, n) result(x)
! np.linspace(a, b, n)
real(dp), intent(in) :: a, b
integer, intent(in) :: n
real(dp) :: x(n)
integer :: i
if (n == 1) then
   x = a
   return
end if
do i = 1, n
   x(i) = a + (b - a)*real(i - 1, dp)/real(n - 1, dp)
end do
x(n) = b
end function linspace

function nan_to_zero(x) result(y)
real(dp), intent(in) :: x(:, :)
real(dp) :: y(size(x, 1), size(x, 2))
y = merge(x, 0.0_dp, .not. is_nan(x))
end function nan_to_zero

function int_to_str(i) result(s)
integer, intent(in) :: i
character(len=:), allocatable :: s
character(len=32) :: buf
write (buf, '(i0)') i
s = trim(buf)
end function int_to_str

function real_to_str(x, fmt) result(s)
real(dp), intent(in) :: x
character(len=*), intent(in) :: fmt
character(len=:), allocatable :: s
character(len=64) :: buf
write (buf, fmt) x
s = trim(adjustl(buf))
end function real_to_str

end module tf_utils
