! examples/quickstart.py: two deterministic closed-form Sharpe ratios of the single-filter
! european system, under ar(1) and arfima(0,d,0) volatility-normalized returns (no data needed)
program quickstart
use qis_kinds, only: dp
use tf_conventions, only: AF_DAILY
use tf_sharpe, only: sharpe_ar1, sharpe_arfima
implicit none
real(dp), parameter :: phi = 0.05_dp, d = 0.02_dp, long_span = 63.0_dp
integer, parameter :: n_lags = 1000
write (*, '("ftrendfollowing (Fortran translation of trendfollowing)")')
write (*, '("AR(1): phi=", sp, f6.3, ss, ", span=", i0, " days, annualized Sharpe=", f9.6)') &
   phi, nint(long_span), sharpe_ar1(phi, long_span=long_span, af=AF_DAILY, n_lags=n_lags)
write (*, '("ARFIMA(0,d,0): d=", f5.3, ", span=", i0, " days, annualized Sharpe=", f9.6)') &
   d, nint(long_span), sharpe_arfima(d, phi=0.0_dp, long_span=long_span, af=AF_DAILY, n_lags=n_lags)
write (*, '(a)') 'Conventions: 260 trading days/year; zero underlying drift; one EWMA filter.'
end program quickstart
