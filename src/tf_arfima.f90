! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/processes/arfima.py: simulation of arfima(p,d,q) series, after
! https://github.com/akononovicius/arfima: an ma(q) series of gaussian (or symmetric
! alpha-stable) noise, fractionally integrated by the fast fft-based fractional difference of
! Jensen and Nielsen (2014), then passed through the ar(p) recursion.
! Gaussian noise is drawn from the global numpy-compatible generator of tf_random, so a seeded
! run reproduces scipy.stats.norm.rvs after np.random.seed.
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_arfima
use qis_kinds, only: dp, pi, qis_error
use tf_random, only: global_rng, rng_normal
use tf_fft, only: fft_convolve
implicit none
private
public :: ma_model, arma_model, frac_diff, frac_diff_coefs, arfima, stable_rvs

contains

function stable_rvs(alpha, scale, n) result(x)
! n draws of the symmetric (beta = 0) alpha-stable law with the given scale by the
! Chambers-Mallows-Stuck method (scipy.stats.levy_stable.rvs(alpha, 0, scale=scale) in law;
! the draws themselves differ from scipy's)
real(dp), intent(in) :: alpha, scale
integer, intent(in) :: n
real(dp) :: x(n)
real(dp) :: v, w
integer :: i
if (alpha <= 0.0_dp .or. alpha > 2.0_dp) call qis_error('stable_rvs: alpha must be in (0, 2]')
do i = 1, n
   v = pi*(global_rng%uniform() - 0.5_dp)
   w = -log(1.0_dp - global_rng%uniform())
   if (abs(alpha - 1.0_dp) < 1.0e-12_dp) then
      x(i) = tan(v)
   else
      x(i) = sin(alpha*v)/cos(v)**(1.0_dp/alpha)*(cos((1.0_dp - alpha)*v)/w)**((1.0_dp - alpha)/alpha)
   end if
end do
x = scale*x
end function stable_rvs

function ma_model(params, n_points, noise_std, noise_alpha) result(series)
! discrete series of the ma process x[t] = eps[t] + params(1)*eps[t-1] + params(2)*eps[t-2] ...
! with n_points + q noise draws. As in the Python, the result has n_points values when q = 0
! and n_points - q values otherwise (the first q filled values are dropped twice there)
real(dp), intent(in) :: params(:)
integer, intent(in) :: n_points
real(dp), intent(in), optional :: noise_std, noise_alpha
real(dp), allocatable :: series(:)
real(dp), allocatable :: noise(:), ma_series(:), coeffs(:)
real(dp) :: ns, na
integer :: q, idx, k
ns = 1.0_dp; if (present(noise_std)) ns = noise_std
na = 2.0_dp; if (present(noise_alpha)) na = noise_alpha
q = size(params)
allocate (noise(n_points + q))
if (na == 2.0_dp) then
   call rng_normal(noise)
   noise = ns*noise
else
   noise = stable_rvs(na, ns, n_points + q)
end if
if (q == 0) then
   series = noise
   return
end if
coeffs = [1.0_dp, params]
allocate (ma_series(n_points))
ma_series = 0.0_dp
do idx = q, n_points + q - 1            ! 0-based as in the Python loop
   ma_series(idx - q + 1) = 0.0_dp
   do k = 0, q
      ma_series(idx - q + 1) = ma_series(idx - q + 1) + coeffs(k + 1)*noise(idx - k + 1)
   end do
end do
series = ma_series(q + 1:)
end function ma_model

function arma_model(params, noise) result(series)
! ar recursion x[t] = params(1)*x[t-1] + params(2)*x[t-2] + ... + noise[t] started from zeros
real(dp), intent(in) :: params(:), noise(:)
real(dp) :: series(size(noise))
real(dp), allocatable :: s(:)
integer :: p, n, idx, k
p = size(params)
n = size(noise)
if (p == 0) then
   series = noise
   return
end if
allocate (s(n + p))
s = 0.0_dp
do idx = p + 1, n + p
   s(idx) = noise(idx - p)
   do k = 1, p
      s(idx) = s(idx) + params(k)*s(idx - k)
   end do
end do
series = s(p + 1:)
end function arma_model

function frac_diff_coefs(d, n) result(c)
! coefficients of (1 - L)^d: c_0 = 1, c_k = c_{k-1} (k - d - 1)/k
real(dp), intent(in) :: d
integer, intent(in) :: n
real(dp) :: c(n)
integer :: k
c(1) = 1.0_dp
do k = 1, n - 1
   c(k + 1) = c(k)*(k - d - 1.0_dp)/k
end do
end function frac_diff_coefs

function frac_diff(x, d) result(dx)
! fast fractional difference (Jensen and Nielsen 2014): the first n terms of the convolution of x
! with the coefficients of (1 - L)^d, computed by zero-padded FFTs
real(dp), intent(in) :: x(:), d
real(dp), allocatable :: dx(:)
dx = fft_convolve(x, frac_diff_coefs(d, size(x)), nout=size(x))
end function frac_diff

function arfima(ar_params, d, ma_params, n_points, noise_std, noise_alpha, warmup) result(series)
! series of length n_points from the arfima(len(ar_params), d, len(ma_params)) process with
! warmup extra points generated and discarded
real(dp), intent(in) :: ar_params(:), d, ma_params(:)
integer, intent(in) :: n_points
real(dp), intent(in), optional :: noise_std, noise_alpha
integer, intent(in), optional :: warmup
real(dp), allocatable :: series(:)
real(dp), allocatable :: ma_series(:), s(:)
integer :: wu, n
wu = 0; if (present(warmup)) wu = warmup
ma_series = ma_model(ma_params, n_points + wu, noise_std, noise_alpha)
s = arma_model(ar_params, frac_diff(ma_series, -d))
n = size(s)
if (n_points > n) call qis_error('arfima: too few points generated')
series = s(n - n_points + 1:)
end function arfima

end module tf_arfima
