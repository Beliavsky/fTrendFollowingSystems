! examples/analytic_sharpe_vs_span.py: closed-form gross and net Sharpe ratios of the european
! system as functions of the filter span for the ar(1) and arfima processes. The ar(1)
! autocorrelation channel decays with the span, and long memory creates an interior
! cost-optimal span. Net Sharpe = gross - cost * turnover / (vol_target * sqrt(Var f))
program analytic_sharpe_vs_span
use qis_kinds, only: dp
use tf_autocorrelation, only: population_acf
use tf_sharpe, only: compute_annualised_sharpe, compute_daily_moments
use tf_expected_return, only: expected_turnover
implicit none
real(dp), parameter :: af = 260.0_dp, vol_target = 0.15_dp, cost = 0.0020_dp
real(dp), parameter :: spans(8) = [5.0_dp, 10.0_dp, 21.0_dp, 42.0_dp, 63.0_dp, 125.0_dp, &
   250.0_dp, 520.0_dp]
real(dp) :: phis(3) = [0.05_dp, 0.0_dp, -0.05_dp]
integer :: k
write (*, '(a)') 'AR-1: the cost decides the sign of the short-memory alpha at every span'
call print_table(0.05_dp, 0.0_dp)
call print_table(-0.05_dp, 0.0_dp)
write (*, '(/, a)') 'ARFIMA: three cost-adjusted span-selection regimes (d = 0.02)'
do k = 1, 3
   call print_table(phis(k), 0.02_dp)
end do
contains
subroutine print_table(phi, d)
real(dp), intent(in) :: phi, d
real(dp), allocatable :: rho(:)
real(dp) :: gross, net, mean_f, var_f, turnover
integer :: i
rho = population_acf(n_lags=2000, phi=phi, d=d)
write (*, '(/, "phi = ", sp, f5.2, ss, ", d = ", f4.2, /, a6, 2a10)') phi, d, 'span', 'gross', 'net'
do i = 1, size(spans)
   gross = compute_annualised_sharpe(rho, spans(i), sr_underlying=0.0_dp, af=af)
   call compute_daily_moments(mean_f, var_f, rho, spans(i), mean=0.0_dp, variance=1.0_dp)
   turnover = expected_turnover(spans(i), annualization_factor=af, vol_target=vol_target)
   net = gross - cost*turnover/(vol_target*sqrt(var_f))
   write (*, '(f6.0, 2f10.3)') spans(i), gross, net
end do
end subroutine print_table
end program analytic_sharpe_vs_span
