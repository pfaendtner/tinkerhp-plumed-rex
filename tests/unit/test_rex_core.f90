!
!     Unit tests of the engine-independent part of the PLUMED-REX patch.
!     The procedures under test are included from the same file that is
!     compiled into Tinker-HP (src/plumed_rex_core.inc.f90).
!
!     Build and run:  gfortran -O2 -cpp -I../../src test_rex_core.f90 -o test_rex_core && ./test_rex_core
!     Output: one "PASS|FAIL name detail" line per test, then the first
!     20 random numbers (checked against an exact-integer reference by
!     test_unit.py). Exit status 1 if any test failed.
!
module rex_core
   implicit none
contains
#include "plumed_rex_core.inc.f90"
end module rex_core

program test_rex_core
   use rex_core
   implicit none
   integer :: nfail
   nfail = 0
   call test_rng_published()
   call test_rng_statistics()
   call test_rng_streams_identical()
   call test_partner()
   call test_accept()
   call test_ladder_detailed_balance()
   call print_rng()
   if (nfail .gt. 0) then
      write(*,'(a,i0)') 'FAILED tests: ', nfail
      stop 1
   end if
   write(*,'(a)') 'ALL UNIT TESTS PASSED'
contains

   subroutine report(ok, name, detail)
      logical, intent(in) :: ok
      character(len=*), intent(in) :: name, detail
      if (ok) then
         write(*,'(a,1x,a,2x,a)') 'PASS', name, detail
      else
         write(*,'(a,1x,a,2x,a)') 'FAIL', name, detail
         nfail = nfail + 1
      end if
   end subroutine report

   ! First five outputs for seed 12345 against values computed with exact
   ! integer arithmetic from the published recurrence (test_unit.py
   ! recomputes them and compares 20 values at run time).
   subroutine test_rng_published()
      real(8) :: s(6), ref(5), err
      integer :: i
      character(len=80) :: d
      ref = (/ 0.12701112204657714d0, 0.31852756539679450d0, 0.30918601558327008d0, &
               0.82584686292711362d0, 0.22162991578202290d0 /)
      call rex_rng_seed(s, 12345)
      err = 0
      do i = 1, 5
         err = max(err, abs(rex_rng_next(s) - ref(i)))
      end do
      write(d,'(a,es9.2)') 'max deviation of the first 5 values ', err
      call report(err .lt. 1.0d-15, 'rng_reference_values', trim(d))
   end subroutine test_rng_published

   subroutine test_rng_statistics()
      integer, parameter :: nsamp = 2000000, nbin = 100
      real(8) :: s(6), u, uprev, mean, var, chi2, c1, e
      integer :: i, h(nbin), ib
      character(len=120) :: d
      call rex_rng_seed(s, 2026)
      mean = 0; var = 0; c1 = 0; h = 0; uprev = 0.5d0
      do i = 1, nsamp
         u = rex_rng_next(s)
         mean = mean + u
         var = var + (u-0.5d0)**2
         c1 = c1 + (u-0.5d0)*(uprev-0.5d0)
         uprev = u
         ib = min(nbin, int(u*nbin) + 1)
         h(ib) = h(ib) + 1
      end do
      mean = mean/nsamp; var = var/nsamp; c1 = c1/nsamp/var
      e = real(nsamp,8)/nbin
      chi2 = sum((h - e)**2/e)
      write(d,'(a,f9.6,a,f9.6,a,f9.6,a,f8.2)') 'mean ', mean, ' var ', var, ' lag1 ', c1, ' chi2(99) ', chi2
      ! 5 sigma: mean 0.5 +- 0.00102, var 1/12 +- 0.00026, lag1 +- 0.0035; chi2(99): 99 +- 14, accept 50..160
      call report(abs(mean-0.5d0) .lt. 1.1d-3 .and. abs(var-1.0d0/12.0d0) .lt. 3.0d-4 .and. abs(c1) .lt. 3.6d-3 &
                  .and. chi2 .gt. 50.0d0 .and. chi2 .lt. 160.0d0, 'rng_uniformity', trim(d))
   end subroutine test_rng_statistics

   subroutine test_rng_streams_identical()
      real(8) :: s1(6), s2(6), s3(6)
      integer :: i, ndiff, nsame
      character(len=80) :: d
      call rex_rng_seed(s1, 777); call rex_rng_seed(s2, 777); call rex_rng_seed(s3, 778)
      ndiff = 0; nsame = 0
      do i = 1, 100000
         if (rex_rng_next(s1) .ne. rex_rng_next(s2)) ndiff = ndiff + 1
      end do
      call rex_rng_seed(s1, 777)
      do i = 1, 100000
         if (rex_rng_next(s1) .eq. rex_rng_next(s3)) nsame = nsame + 1
      end do
      write(d,'(a,i0,a,i0)') 'same seed differences ', ndiff, '; different seed coincidences ', nsame
      call report(ndiff .eq. 0 .and. nsame .lt. 5, 'rng_streams', trim(d))
   end subroutine test_rng_streams_identical

   ! Pairing: symmetric, neighbours only, equal to the GROMACS loop
   ! (pair (i-1,i) tried when mod(i,2) == mod(attempt,2)), and every
   ! neighbour pair tried exactly once in two consecutive attempts.
   subroutine test_partner()
      integer :: nrep, ia, i, p, m, ref(0:63), ntried(63), nbad
      character(len=80) :: d
      nbad = 0
      do nrep = 1, 64
         ntried = 0
         do ia = 1, 6
            m = mod(ia,2)
            do i = 0, nrep-1
               ref(i) = i
            end do
            do i = 1, nrep-1
               if (mod(i,2) .eq. m) then
                  ref(i) = i-1; ref(i-1) = i
                  if (ia .le. 2) ntried(i) = ntried(i) + 1
               end if
            end do
            do i = 0, nrep-1
               p = rex_partner(i, nrep, ia)
               if (p .ne. ref(i)) nbad = nbad + 1
               if (p .lt. 0 .or. p .gt. nrep-1) nbad = nbad + 1
               if (abs(p-i) .gt. 1) nbad = nbad + 1
               if (p .ge. 0 .and. p .le. nrep-1) then
                  if (rex_partner(p, nrep, ia) .ne. i) nbad = nbad + 1
               end if
            end do
         end do
         do i = 1, nrep-1
            if (ntried(i) .ne. 1) nbad = nbad + 1
         end do
      end do
      write(d,'(a,i0)') 'violations for 1..64 replicas, 6 attempts: ', nbad
      call report(nbad .eq. 0, 'partner_pattern', trim(d))
   end subroutine test_partner

   subroutine test_accept()
      real(8) :: s(6), delta(3), f, p, sig, zmax, nan
      integer :: i, k, nacc
      integer, parameter :: nsamp = 1000000
      logical :: ok
      character(len=120) :: d
      delta = (/ 0.1d0, 1.0d0, 3.0d0 /)
      call rex_rng_seed(s, 4242)
      zmax = 0
      do k = 1, 3
         nacc = 0
         do i = 1, nsamp
            if (rex_accept(delta(k), rex_rng_next(s))) nacc = nacc + 1
         end do
         f = real(nacc,8)/nsamp; p = exp(-delta(k)); sig = sqrt(p*(1-p)/nsamp)
         zmax = max(zmax, abs(f-p)/sig)
      end do
      nan = 0.0d0; nan = nan/nan
      ok = zmax .lt. 4.0d0
      ok = ok .and. rex_accept(0.0d0, 0.999999d0) .and. rex_accept(-5.0d0, 0.999999d0)
      ok = ok .and. (.not. rex_accept(101.0d0, 1.0d-300)) .and. (.not. rex_accept(nan, 0.0d0))
      write(d,'(a,f6.2,a)') 'max |z| of acceptance frequency vs exp(-delta): ', zmax, ' (delta 0.1, 1, 3; limits and NaN ok)'
      call report(ok, 'metropolis_criterion', trim(d))
   end subroutine test_accept

   ! Whole-scheme test with a known answer: 6 harmonic oscillators
   ! V_i(x) = k/2 (x-c_i)^2 at kT = 1 sampled by Metropolis Monte Carlo,
   ! with exchanges decided by rex_partner / rex_accept exactly as in
   ! plumed_rex. Replica exchange must leave every replica's
   ! distribution unchanged: mean c_i, variance 1/k.
   subroutine test_ladder_detailed_balance()
      integer, parameter :: nrep = 6, nsweep = 400000, nmc = 5
      real(8), parameter :: kf = 4.0d0, step = 1.0d0
      real(8) :: sx(6), se(6), x(0:nrep-1), c(0:nrep-1), xn, dv, t, delta, u
      real(8) :: sm(0:nrep-1), sq(0:nrep-1), mean, var, zm, zv, zmax, accrate
      integer :: is, i, j, ihi, ilo, ntry, nacc, iatt
      logical :: done(0:nrep-1)
      character(len=160) :: d
      call rex_rng_seed(sx, 99); call rex_rng_seed(se, 12345)
      do i = 0, nrep-1
         c(i) = 0.6d0*i; x(i) = c(i)
      end do
      sm = 0; sq = 0; ntry = 0; nacc = 0; iatt = 0
      do is = 1, nsweep
         do i = 0, nrep-1
            do j = 1, nmc
               xn = x(i) + step*(2*rex_rng_next(sx)-1)
               dv = 0.5d0*kf*((xn-c(i))**2 - (x(i)-c(i))**2)
               if (dv .le. 0.0d0) then
                  x(i) = xn
               else if (rex_rng_next(sx) .lt. exp(-dv)) then
                  x(i) = xn
               end if
            end do
         end do
         iatt = iatt + 1
         done = .false.
         do ihi = 1, nrep-1
            if (mod(ihi,2) .ne. mod(iatt,2)) cycle
            ilo = ihi - 1
            if (rex_partner(ilo,nrep,iatt) .ne. ihi) nfail = nfail + 1
            delta = 0.5d0*kf*((x(ihi)-c(ilo))**2 - (x(ilo)-c(ilo))**2) &
                  + 0.5d0*kf*((x(ilo)-c(ihi))**2 - (x(ihi)-c(ihi))**2)
            u = rex_rng_next(se)
            ntry = ntry + 1
            if (rex_accept(delta,u)) then
               t = x(ilo); x(ilo) = x(ihi); x(ihi) = t
               nacc = nacc + 1
            end if
         end do
         do i = 0, nrep-1
            sm(i) = sm(i) + x(i); sq(i) = sq(i) + (x(i)-c(i))**2
         end do
      end do
      zmax = 0
      do i = 0, nrep-1
         mean = sm(i)/nsweep; var = sq(i)/nsweep
         ! conservative effective sample size nsweep/10 for the error bars
         zm = abs(mean-c(i))/sqrt((1.0d0/kf)/(nsweep/10.0d0))
         zv = abs(var-1.0d0/kf)/((1.0d0/kf)*sqrt(2.0d0/(nsweep/10.0d0)))
         zmax = max(zmax, zm, zv)
      end do
      accrate = real(nacc,8)/ntry
      write(d,'(a,f5.2,a,f6.3,a)') 'max |z| of mean and variance over 6 replicas: ', zmax, &
            '; acceptance ', accrate, ' (analytic erfc(0.6) = 0.396)'
      call report(zmax .lt. 4.0d0 .and. abs(accrate-0.3961d0) .lt. 0.01d0, 'ladder_detailed_balance', trim(d))
   end subroutine test_ladder_detailed_balance

   subroutine print_rng()
      real(8) :: s(6)
      integer :: i
      call rex_rng_seed(s, 12345)
      do i = 1, 20
         write(*,'(a,1x,i0,1x,f20.17)') 'RNG', i, rex_rng_next(s)
      end do
   end subroutine print_rng
end program test_rex_core
