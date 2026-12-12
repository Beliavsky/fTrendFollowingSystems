! return processes against trendfollowing.processes: seeded monte carlo paths reproduce the
! numba / numpy draws, the arfima engine and the fft fractional difference
program test_processes
use qis_kinds, only: dp
use tf_testing
use tf_path_engine
use tf_arfima, only: arfima, frac_diff, frac_diff_coefs
use tf_fft, only: fft_convolve
use tf_random, only: rng_normal
implicit none
real(dp), allocatable :: x(:, :), c(:), dc(:), a(:), b(:)
integer :: t, k

call set_seed(7)
call check('paths_wn', simulate_white_noise_paths(n_path=3, m_times=50, mean=0.1_dp, &
   noise_std=2.0_dp, dt=0.5_dp), ref('paths_wn'), 1.0e-13_dp)
call set_seed(8)
call check('paths_ar', simulate_ar_p_paths([0.5_dp, -0.2_dp], n_path=4, m_times=60, mean=0.05_dp, &
   noise_std=1.5_dp), ref('paths_ar'), 1.0e-13_dp)
call set_seed(9)
call check('paths_ma', simulate_ma_q_paths([0.4_dp, 0.1_dp, -0.3_dp], x0=[1.0_dp, 2.0_dp, 3.0_dp], &
   n_path=2, m_times=40), ref('paths_ma'), 1.0e-13_dp)
call set_seed(10)
call check('paths_gen_ar', generate_paths(PT_AR_P, phi=[0.3_dp], n_path=3, m_times=30), &
   ref('paths_gen_ar'), 1.0e-13_dp)
call set_seed(11)
call check('paths_arfima', simulate_arfima_paths([0.2_dp], d=0.2_dp, n_path=2, m_times=300, &
   mean=0.01_dp, noise_std=1.2_dp), ref('paths_arfima'), 1.0e-11_dp)
call set_seed(12)
call check('arfima_ma', arfima([0.3_dp, -0.1_dp], -0.2_dp, [0.5_dp, 0.2_dp], 200, warmup=100), &
   col('arfima_ma'), 1.0e-11_dp)
call check('frac_diff', frac_diff(col('frac_diff_x'), 0.3_dp), col('frac_diff'), 1.0e-12_dp)

! fft convolution against the direct sum
allocate (a(1000), b(77))
call rng_normal(a)
call rng_normal(b)
c = fft_convolve(a, b)
allocate (dc(size(a) + size(b) - 1))
dc = 0.0_dp
do t = 1, size(dc)
   do k = max(1, t - size(a) + 1), min(t, size(b))
      dc(t) = dc(t) + b(k)*a(t - k + 1)
   end do
end do
call check('fft_convolve', c, dc, 1.0e-12_dp)
! the fractional difference of order d followed by -d is the identity
x = reshape(frac_diff(frac_diff(a, 0.35_dp), -0.35_dp), [size(a), 1])
call check('frac_diff_inverse', x(:, 1), a, 1.0e-10_dp)
call check_true('frac_diff_coefs', all(abs(frac_diff_coefs(0.5_dp, 3) - [1.0_dp, -0.5_dp, -0.125_dp]) &
   < 1.0e-15_dp))
call report('test_processes')

contains

function col(name) result(v)
character(len=*), intent(in) :: name
real(dp), allocatable :: v(:)
real(dp), allocatable :: m(:, :)
m = ref(name)
v = m(:, 1)
end function col

end program test_processes
