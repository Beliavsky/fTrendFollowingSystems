! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/analytics/sharpe_test.py: robust test for the difference of two sharpe ratios
! following ledoit and wolf (2008). delta = sr_1 - sr_2 with sr_i = mu_i/sigma_i and
! sigma_i^2 = gamma_i - mu_i^2, gamma_i = E[r_i^2]; the variance of the moment vector
! y_t = (r_1t, r_2t, r_1t^2, r_2t^2) is a bartlett-kernel hac estimate, the standard error
! follows by the delta method and the two-sided p-value uses the normal limit.
! sharpe_difference_test delegates to qis (as the Python does when qis provides the test);
! sharpe_difference_test_legacy is the package's own compatibility implementation.
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_sharpe_test
use qis_kinds, only: dp, is_nan, qis_error
use qis_stats, only: norm_cdf
use qis_sharpe_inference, only: qis_sharpe_difference_test => sharpe_difference_test, &
   sharpe_diff_test_result
implicit none
private
public :: sharpe_diff_test_result, sharpe_difference_test, sharpe_difference_test_legacy

contains

function sharpe_difference_test(returns1, returns2, n_lags, af) result(r)
! test H0: sr(returns1) = sr(returns2) on paired returns (rows where both are present);
! n_lags absent selects the newey-west automatic rule (Python None); af defaults to 12
real(dp), intent(in) :: returns1(:), returns2(:)
integer, intent(in), optional :: n_lags
real(dp), intent(in), optional :: af
type(sharpe_diff_test_result) :: r
integer :: nl
real(dp) :: a
nl = -1; if (present(n_lags)) nl = n_lags
a = 12.0_dp; if (present(af)) a = af
r = qis_sharpe_difference_test(returns1, returns2, n_lags=nl, af=a)
end function sharpe_difference_test

function sharpe_difference_test_legacy(returns1, returns2, n_lags, af) result(r)
! the legacy implementation of sharpe_test.py: unprewhitened bartlett hac with a normal
! reference, n_lags default floor(4*(T/100)^(2/9)); rows with a missing value are dropped
real(dp), intent(in) :: returns1(:), returns2(:)
integer, intent(in), optional :: n_lags
real(dp), intent(in), optional :: af
type(sharpe_diff_test_result) :: r
real(dp), allocatable :: x(:, :), y(:, :)
logical :: joint(size(returns1))
real(dp) :: mu(2), gam(2), var(2), sigma(2), sr(2), grad(4), psi(4, 4), gl(4, 4), w, se, diff, &
   t_stat, a
integer :: n, nl, lag, i
if (size(returns1) /= size(returns2)) call qis_error('sharpe_difference_test: misaligned returns')
a = 12.0_dp; if (present(af)) a = af
joint = .not. (is_nan(returns1) .or. is_nan(returns2))
n = count(joint)
if (n < 24) call qis_error('sharpe_difference_test: joint sample must have at least 24 observations')
allocate (x(n, 2), y(n, 4))
x(:, 1) = pack(returns1, joint)
x(:, 2) = pack(returns2, joint)
mu = sum(x, dim=1)/n
gam = sum(x**2, dim=1)/n
var = gam - mu**2
if (any(var <= 1.0e-12_dp*gam)) call qis_error('sharpe_difference_test: degenerate return variance')
sigma = sqrt(var)
sr = mu/sigma
grad = [gam(1)/sigma(1)**3, -gam(2)/sigma(2)**3, -0.5_dp*mu(1)/sigma(1)**3, 0.5_dp*mu(2)/sigma(2)**3]
y(:, 1) = x(:, 1) - mu(1)
y(:, 2) = x(:, 2) - mu(2)
y(:, 3) = x(:, 1)**2 - gam(1)
y(:, 4) = x(:, 2)**2 - gam(2)
if (present(n_lags)) then
   nl = n_lags
else
   nl = int(floor(4.0_dp*(n/100.0_dp)**(2.0_dp/9.0_dp)))
end if
psi = matmul(transpose(y), y)/n
do lag = 1, nl
   w = 1.0_dp - lag/(nl + 1.0_dp)
   gl = 0.0_dp
   do i = lag + 1, n
      gl = gl + spread(y(i, :), 2, 4)*spread(y(i - lag, :), 1, 4)
   end do
   gl = gl/n
   psi = psi + w*(gl + transpose(gl))
end do
se = sqrt(dot_product(grad, matmul(psi, grad))/n)
diff = sr(1) - sr(2)
t_stat = diff/se
r%sr1_an = sqrt(a)*sr(1)
r%sr2_an = sqrt(a)*sr(2)
r%diff_an = sqrt(a)*diff
r%se_an = sqrt(a)*se
r%t_stat = t_stat
r%p_value = 2.0_dp*(1.0_dp - norm_cdf(abs(t_stat)))
r%n_obs = n
r%n_lags = nl
end function sharpe_difference_test_legacy

end module tf_sharpe_test
