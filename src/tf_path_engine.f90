! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! trendfollowing/processes/path_engine.py: monte carlo path generation for the return processes
! of the paper - white noise, ar(p), ma(q) and arfima - with a common seeded interface.
! Paths are (m_times x n_path). The draws come from the numpy-compatible MT19937 of tf_random:
! after set_seed(s) the white-noise, ar and ma paths equal the numba paths after set_seed(s), and
! the arfima paths equal the Python ones after np.random.seed(s).
! reference: Sepp, A. and Lucic, V., The Science and Practice of Trend-Following Systems,
! https://ssrn.com/abstract=3167787
module tf_path_engine
use qis_kinds, only: dp, qis_error
use tf_random, only: rng_normal, set_seed
use tf_arfima, only: arfima
implicit none
private
public :: PT_WHITE_NOISE, PT_AR_P, PT_MA_Q, PT_ARFIMA, set_seed, generate_paths, &
   simulate_white_noise_paths, simulate_ar_p_paths, simulate_ma_q_paths, simulate_arfima_paths

! ProcessType
integer, parameter :: PT_WHITE_NOISE = 1, PT_AR_P = 2, PT_MA_Q = 3, PT_ARFIMA = 4

contains

function draw_noise(m_times, n_path, noise_std, dt) result(noise)
! sqrt(dt) * np.random.normal(0, noise_std, size=(m_times, n_path)) in C order
integer, intent(in) :: m_times, n_path
real(dp), intent(in) :: noise_std, dt
real(dp) :: noise(m_times, n_path)
real(dp) :: z(n_path, m_times)
call rng_normal(z)
noise = sqrt(dt)*(noise_std*transpose(z))
end function draw_noise

function generate_paths(process_type, phi, ar_params, delta, x0, n_path, m_times, mean, &
   noise_std, dt) result(paths)
! dispatch the path simulation by process type (default PT_AR_P) with common shape handling;
! ar_params default [0.0] for the arfima branch, delta (the arfima d) default 0.1
integer, intent(in), optional :: process_type, n_path, m_times
real(dp), intent(in), optional :: phi(:), ar_params(:), x0(:)
real(dp), intent(in), optional :: delta, mean, noise_std, dt
real(dp), allocatable :: paths(:, :)
integer :: pt, np_, mt
real(dp) :: dl, mu, ns, h
pt = PT_AR_P; if (present(process_type)) pt = process_type
np_ = 1; if (present(n_path)) np_ = n_path
mt = 100; if (present(m_times)) mt = m_times
dl = 0.1_dp; if (present(delta)) dl = delta
mu = 0.0_dp; if (present(mean)) mu = mean
ns = 1.0_dp; if (present(noise_std)) ns = noise_std
h = 1.0_dp; if (present(dt)) h = dt
select case (pt)
case (PT_WHITE_NOISE)
   paths = simulate_white_noise_paths(np_, mt, mu, ns, h)
case (PT_AR_P)
   if (.not. present(phi)) call qis_error('generate_paths: phi is required for ar(p)')
   paths = simulate_ar_p_paths(phi, x0, np_, mt, mu, ns, h)
case (PT_MA_Q)
   if (.not. present(phi)) call qis_error('generate_paths: phi is required for ma(q)')
   paths = simulate_ma_q_paths(phi, x0, np_, mt, mu, ns, h)
case (PT_ARFIMA)
   if (present(ar_params)) then
      paths = simulate_arfima_paths(ar_params, dl, np_, mt, mu, ns, h)
   else
      paths = simulate_arfima_paths([0.0_dp], dl, np_, mt, mu, ns, h)
   end if
case default
   call qis_error('generate_paths: unknown process type')
end select
end function generate_paths

function simulate_white_noise_paths(n_path, m_times, mean, noise_std, dt) result(xt)
! white noise returns mean*dt + sqrt(dt)*noise_std*eps
integer, intent(in), optional :: n_path, m_times
real(dp), intent(in), optional :: mean, noise_std, dt
real(dp), allocatable :: xt(:, :)
integer :: np_, mt
real(dp) :: mu, ns, h
np_ = 1; if (present(n_path)) np_ = n_path
mt = 100; if (present(m_times)) mt = m_times
mu = 0.0_dp; if (present(mean)) mu = mean
ns = 1.0_dp; if (present(noise_std)) ns = noise_std
h = 1.0_dp; if (present(dt)) h = dt
xt = mu*h + draw_noise(mt, np_, ns, h)
end function simulate_white_noise_paths

function simulate_ar_p_paths(phi, x0, n_path, m_times, mean, noise_std, dt) result(xt)
! ar(p) paths x_t = c + sum_i phi_i x_{t-i} + noise_t for t > p, with the first p rows set to x0
! (default zeros); c = mean*dt
real(dp), intent(in) :: phi(:)
real(dp), intent(in), optional :: x0(:)
integer, intent(in), optional :: n_path, m_times
real(dp), intent(in), optional :: mean, noise_std, dt
real(dp), allocatable :: xt(:, :)
real(dp), allocatable :: noise(:, :)
integer :: np_, mt, p, t, i, j
real(dp) :: mu, ns, h
np_ = 1; if (present(n_path)) np_ = n_path
mt = 100; if (present(m_times)) mt = m_times
mu = 0.0_dp; if (present(mean)) mu = mean
ns = 1.0_dp; if (present(noise_std)) ns = noise_std
h = 1.0_dp; if (present(dt)) h = dt
noise = draw_noise(mt, np_, ns, h)
p = size(phi)
allocate (xt(mt, np_))
xt = 0.0_dp
if (present(x0)) then
   if (size(x0) /= p) call qis_error('simulate_ar_p_paths: x0 must have size(phi) values')
   do j = 1, np_
      xt(1:p, j) = x0
   end do
end if
do t = p + 1, mt
   xt(t, :) = mu*h + noise(t, :)
   do i = 1, p
      xt(t, :) = xt(t, :) + phi(i)*xt(t - i, :)
   end do
end do
end function simulate_ar_p_paths

function simulate_ma_q_paths(phi, x0, n_path, m_times, mean, noise_std, dt) result(xt)
! ma(q) paths x_t = c + eps_t + sum_i theta_i eps_{t-i} for t > q, the first q rows set to x0
real(dp), intent(in) :: phi(:)
real(dp), intent(in), optional :: x0(:)
integer, intent(in), optional :: n_path, m_times
real(dp), intent(in), optional :: mean, noise_std, dt
real(dp), allocatable :: xt(:, :)
real(dp), allocatable :: noise(:, :)
integer :: np_, mt, p, t, i, j
real(dp) :: mu, ns, h
np_ = 1; if (present(n_path)) np_ = n_path
mt = 100; if (present(m_times)) mt = m_times
mu = 0.0_dp; if (present(mean)) mu = mean
ns = 1.0_dp; if (present(noise_std)) ns = noise_std
h = 1.0_dp; if (present(dt)) h = dt
noise = draw_noise(mt, np_, ns, h)
p = size(phi)
allocate (xt(mt, np_))
xt = 0.0_dp
if (present(x0)) then
   if (size(x0) /= p) call qis_error('simulate_ma_q_paths: x0 must have size(phi) values')
   do j = 1, np_
      xt(1:p, j) = x0
   end do
end if
do t = p + 1, mt
   xt(t, :) = mu*h + noise(t, :)
   do i = 1, p
      xt(t, :) = xt(t, :) + phi(i)*noise(t - i, :)
   end do
end do
end function simulate_ma_q_paths

function simulate_arfima_paths(ar_params, d, n_path, m_times, mean, noise_std, dt, warmup) &
   result(xt)
! arfima(p,d,0) paths from the fractional-differencing engine of tf_arfima with 2**16 warmup
! points per path (unit noise), scaled as mean*dt + sqrt(dt)*noise_std*x
real(dp), intent(in) :: ar_params(:)
real(dp), intent(in), optional :: d, mean, noise_std, dt
integer, intent(in), optional :: n_path, m_times, warmup
real(dp), allocatable :: xt(:, :)
real(dp), allocatable :: zero(:)
integer :: np_, mt, n, wu
real(dp) :: dd, mu, ns, h
dd = 0.15_dp; if (present(d)) dd = d
np_ = 1; if (present(n_path)) np_ = n_path
mt = 100; if (present(m_times)) mt = m_times
mu = 0.0_dp; if (present(mean)) mu = mean
ns = 1.0_dp; if (present(noise_std)) ns = noise_std
h = 1.0_dp; if (present(dt)) h = dt
wu = 2**16; if (present(warmup)) wu = warmup
allocate (xt(mt, np_), zero(0))
do n = 1, np_
   xt(:, n) = arfima(ar_params, dd, zero, mt, warmup=wu)
end do
xt = mu*h + sqrt(h)*ns*xt
end function simulate_arfima_paths

end module tf_path_engine
