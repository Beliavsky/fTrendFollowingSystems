! arfima(1,d,0) estimation: autocovariances and exact likelihood against a brute-force Python
! Toeplitz computation (Sowell autocovariances, scipy solve_toeplitz), the MLE against the scipy
! Nelder-Mead optimum of that likelihood, and parameter recovery on simulated series
program test_arfima_fit
use qis_kinds, only: dp
use tf_testing
use tf_arfima_fit
use tf_path_engine, only: set_seed, simulate_arfima_paths
use tf_autocorrelation, only: population_acf
implicit none
real(dp), allocatable :: x(:), e(:, :), a(:, :), xs(:, :), g(:)
real(dp) :: ll, mu, s2, im
type(arfima_fit_t) :: f, fw, f0
integer :: k

e = ref('arfima_acvf')
allocate (a(50, 3))
a(:, 1) = arfima_autocovariance(0.3_dp, 0.2_dp, 50)
a(:, 2) = arfima_autocovariance(-0.6_dp, -0.1_dp, 50)
a(:, 3) = arfima_autocovariance(0.0_dp, 0.3_dp, 50)
call check('arfima_acvf', a, e, 1.0e-12_dp)
call check('arfima_acvf_spectral', a([1, 2, 6, 21], :), ref('arfima_acvf_spectral'), 1.0e-11_dp)
! the convolution path of long samples against the Sowell autocorrelations
g = arfima_autocovariance(0.95_dp, 0.1_dp, 4000)
call check('arfima_acvf_long', g/g(1), population_acf(n_lags=3999, phi=0.95_dp, d=0.1_dp), 1.0e-10_dp)

x = col('arfima_fit_x')
e = ref('arfima_loglik')
deallocate (a)
allocate (a(size(e, 1), 5))
do k = 1, size(e, 1)
   call profile_loglik(x, e(k, 1), e(k, 2), ll, mu, s2, im)
   a(k, :) = [e(k, 1), e(k, 2), ll, mu, s2]
end do
call check('arfima_profile_loglik', a, e, 1.0e-10_dp)
call check_scalar('arfima_loglik_at_mu', arfima_loglik(x, e(1, 1), e(1, 2), e(1, 4)), e(1, 3), 1.0e-10_dp)
call check_scalar('arfima_loglik_sigma2', arfima_loglik(x, e(1, 1), e(1, 2), e(1, 4), e(1, 5)), &
   e(1, 3), 1.0e-10_dp)

f = fit_arfima(x)
e = ref('arfima_mle')
call check('arfima_mle_params', [f%table(1, 1), f%table(2, 1), f%table(3, 1), f%sigma2], &
   e(1:4, 1), 1.0e-5_dp)
call check_scalar('arfima_mle_loglik', f%loglik, e(5, 1), 1.0e-9_dp)
call check_true('arfima_mle_loglik_not_below_scipy', f%loglik >= e(5, 1) - 1.0e-7_dp)
call print_fit('MLE on the 600-point reference series', f)

! recovery on a long simulated series: phi = 0.3, d = 0.2, mean 0.1
call set_seed(2024)
xs = simulate_arfima_paths([0.3_dp], d=0.2_dp, n_path=1, m_times=3000, mean=0.1_dp)
f = fit_arfima(xs(:, 1))
fw = fit_arfima(xs(:, 1), method='whittle')
call print_fit('MLE, simulated phi = 0.3, d = 0.2, n = 3000', f)
call print_fit('Whittle, same series', fw)
call check_true('mle_recovers_phi', abs(f%table(1, 1) - 0.3_dp) < 4.0_dp*f%table(1, 3))
call check_true('mle_recovers_d', abs(f%table(2, 1) - 0.2_dp) < 4.0_dp*f%table(2, 3))
call check_true('mle_sigma2_near_1', abs(f%sigma2 - 1.0_dp) < 0.1_dp)
call check_true('observed_vs_theoretical_se', all(abs(f%table(1:2, 2)/f%table(1:2, 3) - 1.0_dp) < 0.35_dp))
call check_true('whittle_close_to_mle', all(abs(fw%table(1:2, 1) - f%table(1:2, 1)) < 2.0_dp*f%table(1:2, 3)))
f0 = fit_arfima(xs(:, 1), include_ar=.false.)
call print_fit('ARFIMA(0,d,0) fit of the same series', f0)
call check_true('arfima0d0_d_absorbs_ar', f0%table(2, 1) > f%table(2, 1))
call report('test_arfima_fit')

contains

function col(name) result(v)
character(len=*), intent(in) :: name
real(dp), allocatable :: v(:)
real(dp), allocatable :: m(:, :)
m = ref(name)
v = m(:, 1)
end function col

subroutine print_fit(title, r)
character(len=*), intent(in) :: title
type(arfima_fit_t), intent(in) :: r
integer :: i
write (*, '(/, a, " (", a, ", n = ", i0, ", evaluations ", i0, ")")') title, trim(r%method), r%n_obs, r%n_eval
write (*, '(12x, 5a14)') r%columns
do i = 1, 3
   write (*, '(a12, 5f14.6)') r%params(i), r%table(i, :)
end do
write (*, '("sigma2 = ", f0.6, ", loglik = ", f0.4, /)') r%sigma2, r%loglik
end subroutine print_fit

end program test_arfima_fit
