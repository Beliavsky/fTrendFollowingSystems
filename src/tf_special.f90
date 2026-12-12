! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! The scipy pieces used by the analytics: the Gauss hypergeometric function 2F1 for |z| < 1
! (scipy.special.hyp2f1 on the arguments of the Sowell autocovariance), the first-order
! recursive filter of scipy.signal.lfilter([1], [1, -a], x), and Brent's root finder
! (scipy.optimize.brentq).
module tf_special
use qis_kinds, only: dp, nan, qis_error
implicit none
private
public :: hyp2f1, lfilter_ar1, brentq, root_fn

abstract interface
   real(dp) function root_fn(x)
      import :: dp
      real(dp), intent(in) :: x
   end function root_fn
end interface

contains

real(dp) function hyp2f1(a, b, c, z) result(f)
! 2F1(a, b; c; z) = sum_k (a)_k (b)_k / ((c)_k k!) z^k by its power series, for |z| < 1 and c
! not a non-positive integer. The series is summed until the terms (which may first grow when c
! is negative) have decayed below 1e-17 of the running sum for several consecutive terms.
real(dp), intent(in) :: a, b, c, z
real(dp) :: term, ck
integer :: k, nsmall
integer, parameter :: kmax = 10000000
if (abs(z) >= 1.0_dp) call qis_error('hyp2f1: the series needs |z| < 1')
if (c <= 0.0_dp .and. abs(c - anint(c)) < 1.0e-14_dp) &
   call qis_error('hyp2f1: c must not be a non-positive integer')
f = 1.0_dp
term = 1.0_dp
nsmall = 0
do k = 0, kmax
   ck = c + k
   term = term*(a + k)*(b + k)/(ck*(k + 1))*z
   f = f + term
   if (term == 0.0_dp) exit
   if (abs(term) <= 1.0e-17_dp*abs(f)) then
      ! stop only once the ratio of successive terms is below one (past any growth phase)
      if (abs((a + k + 1)*(b + k + 1)/((ck + 1.0_dp)*(k + 2))*z) < 1.0_dp) then
         nsmall = nsmall + 1
         if (nsmall >= 3) exit
      end if
   else
      nsmall = 0
   end if
end do
end function hyp2f1

function lfilter_ar1(x, a) result(y)
! scipy.signal.lfilter([1.0], [1.0, -a], x): y_t = x_t + a y_{t-1}, y_0 = x_0
real(dp), intent(in) :: x(:), a
real(dp) :: y(size(x))
integer :: t
if (size(x) == 0) return
y(1) = x(1)
do t = 2, size(x)
   y(t) = x(t) + a*y(t - 1)
end do
end function lfilter_ar1

real(dp) function brentq(f, xa, xb, xtol, rtol, maxiter) result(xroot)
! scipy.optimize.brentq: Brent's method (inverse quadratic interpolation, secant and bisection)
! for a root of f bracketed by [xa, xb]; the defaults are scipy's xtol = 2e-12, rtol = 4 eps
procedure(root_fn) :: f
real(dp), intent(in) :: xa, xb
real(dp), intent(in), optional :: xtol, rtol
integer, intent(in), optional :: maxiter
real(dp) :: xpre, xcur, xblk, fpre, fcur, fblk, spre, scur, sbis, delta, stry, dpre, dblk, xt, rt
integer :: i, mi
xt = 2.0e-12_dp; if (present(xtol)) xt = xtol
rt = 4.0_dp*epsilon(1.0_dp); if (present(rtol)) rt = rtol
mi = 100; if (present(maxiter)) mi = maxiter
xpre = xa; xcur = xb
fpre = f(xpre); fcur = f(xcur)
xblk = 0.0_dp; fblk = 0.0_dp; spre = 0.0_dp; scur = 0.0_dp
if (fpre*fcur > 0.0_dp) call qis_error('brentq: f(a) and f(b) must have different signs')
if (fpre == 0.0_dp) then
   xroot = xpre; return
end if
if (fcur == 0.0_dp) then
   xroot = xcur; return
end if
do i = 1, mi
   if (fpre /= 0.0_dp .and. fcur /= 0.0_dp .and. sign(1.0_dp, fpre) /= sign(1.0_dp, fcur)) then
      xblk = xpre; fblk = fpre
      spre = xcur - xpre; scur = spre
   end if
   if (abs(fblk) < abs(fcur)) then
      xpre = xcur; xcur = xblk; xblk = xpre
      fpre = fcur; fcur = fblk; fblk = fpre
   end if
   delta = 0.5_dp*(xt + rt*abs(xcur))
   sbis = 0.5_dp*(xblk - xcur)
   if (fcur == 0.0_dp .or. abs(sbis) < delta) then
      xroot = xcur; return
   end if
   if (abs(spre) > delta .and. abs(fcur) < abs(fpre)) then
      if (xpre == xblk) then
         stry = -fcur*(xcur - xpre)/(fcur - fpre)          ! interpolate
      else
         dpre = (fpre - fcur)/(xpre - xcur)                ! extrapolate
         dblk = (fblk - fcur)/(xblk - xcur)
         stry = -fcur*(fblk*dblk - fpre*dpre)/(dblk*dpre*(fblk - fpre))
      end if
      if (2.0_dp*abs(stry) < min(abs(spre), 3.0_dp*abs(sbis) - delta)) then
         spre = scur; scur = stry                          ! good short step
      else
         spre = sbis; scur = sbis                          ! bisect
      end if
   else
      spre = sbis; scur = sbis
   end if
   xpre = xcur; fpre = fcur
   if (abs(scur) > delta) then
      xcur = xcur + scur
   else
      xcur = xcur + sign(delta, sbis)
   end if
   fcur = f(xcur)
end do
xroot = xcur
end function brentq

end module tf_special
