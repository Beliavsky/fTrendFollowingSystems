! Fortran translation of TrendFollowingSystems by Artur Sepp and Vladimir Lucic, MIT License.
! Radix-2 complex FFT standing in for scipy.fft.fft / ifft in the fast fractional difference of
! processes/arfima.py, with a real linear convolution built on it.
module tf_fft
use qis_kinds, only: dp, pi, qis_error
implicit none
private
public :: fft_inplace, next_pow2, fft_convolve

contains

integer function next_pow2(n) result(m)
! smallest power of two >= n (n >= 1)
integer, intent(in) :: n
m = 1
do while (m < n)
   m = 2*m
end do
end function next_pow2

subroutine fft_inplace(x, inverse)
! in-place iterative radix-2 FFT of x (size a power of two): X_k = sum_t x_t exp(-2 pi i k t/n);
! inverse uses exp(+...) and divides by n, as numpy / scipy ifft
complex(dp), intent(inout) :: x(0:)
logical, intent(in), optional :: inverse
integer :: n, i, j, k, m, half
complex(dp) :: w, wm, t, u
real(dp) :: sgn
logical :: inv
inv = .false.
if (present(inverse)) inv = inverse
n = size(x)
if (n <= 1) return
if (iand(n, n - 1) /= 0) call qis_error('fft_inplace: size must be a power of two')
! bit reversal permutation
j = 0
do i = 0, n - 2
   if (i < j) then
      t = x(i); x(i) = x(j); x(j) = t
   end if
   k = n/2
   do while (k <= j)
      j = j - k
      k = k/2
   end do
   j = j + k
end do
sgn = -1.0_dp
if (inv) sgn = 1.0_dp
m = 2
do while (m <= n)
   half = m/2
   wm = cmplx(cos(2.0_dp*pi/m), sgn*sin(2.0_dp*pi/m), dp)
   do k = 0, n - 1, m
      w = (1.0_dp, 0.0_dp)
      do j = 0, half - 1
         ! accurate twiddle: recompute every 64 steps to bound rounding growth
         if (iand(j, 63) == 0) w = cmplx(cos(2.0_dp*pi*j/m), sgn*sin(2.0_dp*pi*j/m), dp)
         t = w*x(k + j + half)
         u = x(k + j)
         x(k + j) = u + t
         x(k + j + half) = u - t
         w = w*wm
      end do
   end do
   m = 2*m
end do
if (inv) x = x/real(n, dp)
end subroutine fft_inplace

function fft_convolve(a, b, nout) result(c)
! first nout terms of the linear convolution c_t = sum_k a_k b_{t-k} (default the full length
! size(a)+size(b)-1), computed with zero-padded FFTs
real(dp), intent(in) :: a(:), b(:)
integer, intent(in), optional :: nout
real(dp), allocatable :: c(:)
complex(dp), allocatable :: fa(:), fb(:)
integer :: n, nfull, no
nfull = size(a) + size(b) - 1
no = nfull
if (present(nout)) no = min(nout, nfull)
n = next_pow2(nfull)
allocate (fa(0:n - 1), fb(0:n - 1))
fa = (0.0_dp, 0.0_dp); fb = (0.0_dp, 0.0_dp)
fa(0:size(a) - 1) = cmplx(a, 0.0_dp, dp)
fb(0:size(b) - 1) = cmplx(b, 0.0_dp, dp)
call fft_inplace(fa)
call fft_inplace(fb)
fa = fa*fb
call fft_inplace(fa, inverse=.true.)
c = real(fa(0:no - 1), dp)
end function fft_convolve

end module tf_fft
