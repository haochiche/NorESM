program test_slf
  use slf_diagnostics
  use iso_fortran_env, only: r8 => real64
  implicit none
  real(r8), parameter :: eps=2.e-14_r8, temp=263.15_r8
  real(r8) :: tb(2,9), sb(2,11), x(3,4), hist(11,2), denom(2), f, mu, rho, expected, actual
  type(slf_column) :: col
  integer :: t, s, j
  ! Use the CAM bounds from micro_mg_cam.F90 via test_slf.py.
  include 'cam_bins.inc'
  tb = isotherms_mpc_bounds
  sb = slfbins_bounds
  ! Compare the direct second moment with the analytic gamma integral.
  do j=0,30
     mu = 0.5_r8*j
     rho = 0.3_r8 + 0.03_r8*j
     expected = acos(-1._r8)*1.e8_r8*gamma(mu+3._r8)/gamma(mu+1._r8)*rho*1.e-2_r8/(2.e5_r8)**2
     actual = liquid_surface_density(1.e8_r8,mu,2.e5_r8,rho)
     if (abs(actual-expected)>eps*expected) error stop 'full droplet surface area density'
  end do
  if (liquid_surface_density(1.e8_r8,2._r8,0._r8,1._r8)/=0._r8) error stop 'zero slope'
  if (liquid_surface_density(0._r8,2._r8,2.e5_r8,1._r8)/=0._r8) error stop 'no droplets'
  col = slf_column()
  call layer(0.3_r8)
  if (any(abs(x(:,slf_all)-0.4_r8*[0.5_r8,0.75_r8,1._r8])>eps)) error stop 'ratios'
  if (t/=7 .or. s/=6 .or. any(x(:,slf_top:)/=0._r8)) error stop 'thin'
  call layer(1._r8)
  if (any(x(slf_weight,:)/=0.4_r8)) error stop 'first top'
  call layer(1._r8)
  if (any(x(:,slf_top:)/=0._r8)) error stop 'second top'
  col = slf_column()
  call layer(4._r8)
  if (any(x(slf_weight,:)/=[0.4_r8,0.4_r8,0._r8,0._r8])) error stop 'opaque layer'
  call layer(1._r8)
  if (any(x(slf_weight,:)/=[0.4_r8,0._r8,0.4_r8,0._r8])) error stop 'below opaque'
  col = slf_column()
  call layer(3._r8)
  call layer(1._r8)
  if (any(x(slf_weight,:)/=[0.4_r8,0.4_r8,0.4_r8,0._r8])) error stop 'tau exactly three'
  col = slf_column()
  call layer(4._r8,cloud=0._r8)
  call layer(4._r8,q=1.e-7_r8)
  call layer(1._r8)
  if (any(x(slf_weight,:)/=0.4_r8)) error stop 'ineligible opaque'
  col = slf_column()
  call layer(1._r8,tk=tb(1,7))
  if (t/=0 .or. s==0) error stop 'lower isotherm edge'
  call layer(1._r8,tk=tb(2,7))
  if (t/=7 .or. any(x(:,slf_top:)/=0._r8)) error stop 'choose before binning'
  col = slf_column()
  call slf_layer(col,0.4_r8,1.e-5_r8,1._r8,temp,0._r8,0._r8,1._r8,0._r8,tb,sb,x,t,s)
  if (any(x/=0._r8) .or. t/=0 .or. s/=0) error stop 'empty area'
  call slf_layer(col,0.4_r8,1.e-5_r8,1._r8,temp,1._r8,0._r8,0._r8,0._r8,tb,sb,x,t,s)
  if (any(x/=0._r8) .or. t/=0 .or. s/=0) error stop 'empty mass'
  ! Exercise every actual lower bin edge including pure ice and pure liquid.
  hist = 0._r8
  denom = 0._r8
  col = slf_column()
  do j=1,11
     f = sb(1,j)
     call slf_layer(col,0.4_r8,1.e-5_r8,merge(4._r8,1._r8,j==8),temp,f,1-f,f,1-f,tb,sb,x,t,s)
     if (s/=j .or. t/=7) error stop 'SLF edge'
     if (abs(x(slf_area,slf_all)-0.4_r8*f)>eps) error stop 'area weighting'
     if (abs(x(slf_mass,slf_all)-0.4_r8*f)>eps) error stop 'mass weighting'
     hist(s,:) = hist(s,:) + x(slf_weight,1:2)
     denom = denom + x(slf_weight,1:2)
  end do
  if (any(abs(sum(hist,dim=1)-denom)>eps)) error stop 'histogram sum'
  if (any(abs(denom-[4.4_r8,3.2_r8])>eps)) error stop 'sample weights'
  print *, 'PASS SLF formulas, weights, selectors, temperature bounds and 11 histogram edges'
contains
  subroutine layer(tau,cloud,q,tk)
    real(r8), intent(in) :: tau
    real(r8), optional, intent(in) :: cloud, q, tk
    real(r8) :: c, qi, tk0
    c=0.4_r8
    qi=1.e-5_r8
    tk0=temp
    if (present(cloud)) c=cloud
    if (present(q)) qi=q
    if (present(tk)) tk0=tk
    call slf_layer(col,c,qi,tau,tk0,1._r8,1._r8, &
                   3.e-5_r8,1.e-5_r8,tb,sb,x,t,s)
  end subroutine
end program
