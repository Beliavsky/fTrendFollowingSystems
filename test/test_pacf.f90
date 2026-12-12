! partial autocorrelations against statsmodels.tsa.stattools (python/ref_all.py)
program test_pacf
use qis_kinds, only: dp
use tf_testing
use tf_pacf
implicit none
real(dp), allocatable :: y(:), p(:), ci(:, :), rho(:), arc(:), acf_o(:), s2(:), acv(:), m(:, :), &
   pacfs(:, :), mp(:), sp(:)
real(dp) :: sigma, sv
character(len=16) :: methods(8) = [character(len=16) :: 'ywadjusted', 'ywmle', 'ols', &
   'ols-inefficient', 'ols-adjusted', 'ldadjusted', 'ldbiased', 'burg']
integer :: k

y = col('pacf_x')
do k = 1, size(methods)
   call check('pacf_'//trim(methods(k)), pacf(y, 15, trim(methods(k))), col('pacf_'//trim(methods(k))), &
      1.0e-11_dp)
end do
call check('pacf_default', pacf(y), col('pacf_default'), 1.0e-11_dp)
p = pacf(y, 10)
ci = pacf_confint(p, size(y), 0.05_dp)
call check('pacf_ci', ci, ref('pacf_ci'), 1.0e-11_dp)
call check('acf', acf(y, 20), col('acf_x'), 1.0e-12_dp)
acv = acovf(y, adjusted=.true.)
call check('acovf_adj', acv(1:30), col('acovf_adj'), 1.0e-12_dp)
call yule_walker(y, 4, rho, sigma, method='mle')
call check('yule_walker', [rho, sigma], col('yule_walker'), 1.0e-11_dp)
acv = acovf(y, nlag=8)
call levinson_durbin(acv, 8, p, arc, sv)
call check('levinson_durbin', [arc, sv], col('ld_arcoefs'), 1.0e-11_dp)
call pacf_burg(y, p, s2, nlags=8)
call check('burg_sigma2', s2, col('burg_sigma2'), 1.0e-11_dp)
call levinson_durbin_pacf([1.0_dp, 0.5_dp, -0.2_dp, 0.1_dp, 0.05_dp], arc, acf_o)
call check('ldp_arcoefs', arc, col('ldp_arcoefs'), 1.0e-13_dp)
call check('ldp_acf', acf_o, col('ldp_acf'), 1.0e-13_dp)
m = ref('pacf_paths')
call estimate_pacf_from_paths(m, pacfs, mp, sp, nlags=10)
call check('pacf_paths', reshape([pacfs, mp, sp], [11, size(m, 2) + 2]), ref('pacf_paths_out'), 1.0e-11_dp)
call report('test_pacf')

contains

function col(name) result(v)
character(len=*), intent(in) :: name
real(dp), allocatable :: v(:)
real(dp), allocatable :: mm(:, :)
mm = ref(name)
v = reshape(mm, [size(mm)])
end function col

end program test_pacf
