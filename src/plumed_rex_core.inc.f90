!
!     plumed_rex_core.inc.f90
!
!     Engine-independent helper procedures for PLUMED replica exchange
!     in Tinker-HP (keyword PLUMED-REX). This file has no dependence on
!     Tinker-HP modules: it is included by the plumed submodule
!     (source/plumed.f90) and, unchanged, by the stand-alone unit tests
!     (tests/unit/test_rex_core.f90), so the tested code is the code
!     that runs.
!
!     rex_rng_seed / rex_rng_next   MRG32k3a uniform generator
!     rex_partner                   neighbour pairing for one attempt
!     rex_accept                    Metropolis criterion
!
!     MRG32k3a: P. L Ecuyer, "Good parameters and implementations for
!     combined multiple recursive random number generators",
!     Operations Research 47, 159-164 (1999). The double-precision
!     formulation below is exact (all intermediate values are integers
!     below 2**53), so every replica that starts from the same seed
!     produces the same stream on any IEEE-754 platform.
!
!     License: MIT (this file is original work; it contains no
!     Tinker-HP or PLUMED source code).
!
      subroutine rex_rng_seed(state, seed)
         implicit none
         real(8), intent(out) :: state(6)
         integer, intent(in)  :: seed
         integer :: s
!        every component must lie in [1, m2-1]; m2 = 4294944443 exceeds
!        the largest default integer, so only zero has to be excluded
         s = abs(seed)
         if (s .eq. 0) s = 12345
         state(:) = real(s,8)
      end subroutine rex_rng_seed

      function rex_rng_next(state) result(u)
         implicit none
         real(8), intent(inout) :: state(6)
         real(8) :: u
         real(8), parameter :: m1   = 4294967087.0d0
         real(8), parameter :: m2   = 4294944443.0d0
         real(8), parameter :: a12  = 1403580.0d0
         real(8), parameter :: a13n = 810728.0d0
         real(8), parameter :: a21  = 527612.0d0
         real(8), parameter :: a23n = 1370589.0d0
         real(8), parameter :: norm = 2.328306549295727688d-10
         real(8) :: p1, p2
         integer(8) :: k
!        first component
         p1 = a12*state(2) - a13n*state(1)
         k  = int(p1/m1,8)
         p1 = p1 - real(k,8)*m1
         if (p1 .lt. 0.0d0) p1 = p1 + m1
         state(1) = state(2)
         state(2) = state(3)
         state(3) = p1
!        second component
         p2 = a21*state(6) - a23n*state(4)
         k  = int(p2/m2,8)
         p2 = p2 - real(k,8)*m2
         if (p2 .lt. 0.0d0) p2 = p2 + m2
         state(4) = state(5)
         state(5) = state(6)
         state(6) = p2
!        combination
         if (p1 .le. p2) then
            u = (p1 - p2 + m1)*norm
         else
            u = (p1 - p2)*norm
         end if
      end function rex_rng_next
!
!     rex_partner: replica (0-based) that replica "irep" is paired with
!     at exchange attempt "iattempt" (1, 2, 3, ...), for "nrep" replicas
!     ordered along the ladder. Pairs alternate between (0,1)(2,3)... on
!     even attempts and (1,2)(3,4)... on odd attempts, the scheme used by
!     GROMACS (pair (i-1,i) is tried when mod(i,2) == mod(attempt,2)).
!     A replica without a partner at this attempt is returned unchanged.
!
      pure function rex_partner(irep, nrep, iattempt) result(partner)
         implicit none
         integer, intent(in) :: irep, nrep, iattempt
         integer :: partner, m
         m = mod(iattempt,2)
         partner = irep
         if (irep .ge. 1 .and. mod(irep,2) .eq. m) then
            partner = irep - 1
         else if (irep+1 .le. nrep-1 .and. mod(irep+1,2) .eq. m) then
            partner = irep + 1
         end if
      end function rex_partner
!
!     rex_accept: Metropolis criterion. "delta" is the change of the
!     total (reduced) bias energy caused by the swap, in units of kT:
!       delta = [V_i(x_j) - V_i(x_i) + V_j(x_i) - V_j(x_j)] / kT
!     "u" is a uniform random number in (0,1).
!
      pure function rex_accept(delta, u) result(accept)
         implicit none
         real(8), intent(in) :: delta, u
         logical :: accept
         if (delta .ne. delta) then
            accept = .false.              ! NaN: never exchange
         else if (delta .le. 0.0d0) then
            accept = .true.
         else if (delta .gt. 100.0d0) then
            accept = .false.
         else
            accept = (u .lt. exp(-delta))
         end if
      end function rex_accept
