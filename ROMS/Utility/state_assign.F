#include "cppdefs.h"
      MODULE state_assign_mod
!
!git $Id$
!================================================== Hernan G. Arango ===
!  Copyright (c) 2002-2026 The ROMS Group                              !
!    Licensed under a MIT/X style license                              !
!    See License_ROMS.md                                               !
!=======================================================================
!                                                                      !
!  This module associates/disassociates temporary work state variables !
!  "my_var" from ROMS kernel variables for efficient use of computer   !
!  memory.                                                             !
!                                                                      !
!  In the 4D-Var algorithms, several state/control vector copies are   !
!  needed to store ROMS trajectories, background, error covariance     !
!  standard deviations, error covariance normalization coefficients,   !
!  impulse forcing, eigenvectors, conjugate directions, and other      !
!  transformations. They are also used to read/write state vectors     !
!  into NetCDF files. The list below documents how these state vectors !
!  are used to help manage memory better in some parts of code.        !
!                                                                      !
!  STATE     ID    INDEX                                               !
!  --------  ----  -----                                               !
!  nl_state  iNLM  1,2     basic nonlinear kernel/prior state          !
!  ad_state  iADM  1,2     basic adjoint kernel/control state          !
!  tl_state  iTLM  1,2     basic tangent linear kernel/control state   !
!            iRPM  1,2     basic representer kernel/control state      !
!  b_state   14    1       initial conditions B normalization          !
!            15    2       model error B normalization                 !
!  e_state   10    1       initial conditions B standard deviations    !
!            11    1       model error B standard deviation            !
!  d_state   18    N/A     conjugate direction, eigenvectors           !
!  f_state   7     N/A     time interpolated impulse forcing           !
!  fG_state  19    1,2     impulse forcing snapshots                   !
!  fS_state  N/A   1,2     time convolutions snapshots (not used here) !
!                                                                      !
!  By default, the pointer sections remap bounds begin at index 1.     !
!  Therefore, it is necessary to explicitly specify all bounds,        !
!  especially for tiled array dimensions.                              !
!                                                                      !
!=======================================================================
!
      USE mod_param
      USE mod_parallel
      USE mod_iounits
      USE mod_ocean
!
      implicit none
!
!-----------------------------------------------------------------------
!  State clone object.
!-----------------------------------------------------------------------
!
      TYPE, PUBLIC :: state_clone
        real(r8), pointer :: zeta(:,:) => NULL()
        real(r8), pointer :: ubar(:,:) => NULL()
        real(r8), pointer :: vbar(:,:) => NULL()
#ifdef SOLVE3D
        real(r8), pointer :: t(:,:,:,:) => NULL()
        real(r8), pointer :: u(:,:,:)   => NULL()
        real(r8), pointer :: v(:,:,:)   => NULL()
#endif
      END TYPE state_clone
!
!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
!
      PUBLIC :: state_assign
      PUBLIC :: state_unassign
!
!:::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::::
!
      CONTAINS
!
! <><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><><>
!
!  The requested state vector, identified by Istate, is associated with
!  the temporary derived-type structure S of TYPE(state_clone) to enable
!  efficient computer memory management. Certain applications require
!  multiple copies of the ROMS state vector (zeta, ubar, vbar, u, v, and
!  tracers).
!
      SUBROUTINE state_assign (ng, tile, Istate, TimeIndex, S)
!
      integer,            intent(in   ) :: ng        ! nested grid
      integer,            intent(in   ) :: tile      ! domain partition
      integer,            intent(in   ) :: Istate    ! state ID
      integer,            intent(in   ) :: TimeIndex ! time level index
      TYPE (state_clone), intent(inout) :: S         ! cloned state
!
      integer                           :: is, ie, js, je, ks, ke
      integer                           :: ls, le
!
!  Initialize.
!
      is=BOUNDS(ng)%LBi(tile)
      ie=BOUNDS(ng)%UBi(tile)
      js=BOUNDS(ng)%LBj(tile)
      je=BOUNDS(ng)%UBj(tile)
      ks=1
      ke=N(ng)
      ls=1
      le=NT(ng)
!
      nullify (S%zeta, S%ubar, S%vbar)
#ifdef SOLVE3D
      nullify (S%t, S%u, S%v)
#endif
!
!  Assign temporarily work state, S, variables to requested ROMS state
!  vector.
!
      SELECT CASE (Istate)
        CASE (iNLM)
          IF (associated(OCEAN(ng)%zeta)) THEN
            S%zeta(is:,js:) => OCEAN(ng)%zeta(is:ie,js:je,              &
     &                                        TimeIndex)
            S%ubar(is:,js:) => OCEAN(ng)%ubar(is:ie,js:je,              &
     &                                        TimeIndex)
            S%vbar(is:,js:) => OCEAN(ng)%vbar(is:ie,js:je,              &
     &                                        TimeIndex)
#ifdef SOLVE3D
            S%t(is:,js:,ks:,ls:) => OCEAN(ng)%t(is:ie,js:je,ks:ke,      &
     &                                          TimeIndex,ls:le)
            S%u(is:,js:,ks:)     => OCEAN(ng)%u(is:ie,js:je,ks:ke,      &
     &                                          TimeIndex)
            S%v(is:,js:,ks:)     => OCEAN(ng)%v(is:ie,js:je,ks:ke,      &
     &                                          TimeIndex)
#endif
            IF (Master) WRITE (stdout,10) 'Nonlinear', TimeIndex
          ELSE
            IF (Master) WRITE (stdout,30) 'Nonlinear'
          END IF

#if defined TANGENT || defined TL_IOMS
        CASE (iTLM, iRPM)
          IF (associated(OCEAN(ng)%tl_zeta)) THEN
            S%zeta(is:,js:) => OCEAN(ng)%tl_zeta(is:ie,js:je,           &
     &                                           TimeIndex)
            S%ubar(is:,js:) => OCEAN(ng)%tl_ubar(is:ie,js:je,           &
     &                                           TimeIndex)
            S%vbar(is:,js:) => OCEAN(ng)%tl_vbar(is:ie,js:je,           &
     &                                           TimeIndex)
# ifdef SOLVE3D
            S%t(is:,js:,ks:,ls:) => OCEAN(ng)%tl_t(is:ie,js:je,ks:ke,   &
     &                                             TimeIndex,ls:le)
            S%u(is:,js:,ks:)     => OCEAN(ng)%tl_u(is:ie,js:je,ks:ke,   &
     &                                             TimeIndex)
            S%v(is:,js:,ks:)     => OCEAN(ng)%tl_v(is:ie,js:je,ks:ke,   &
     &                                             TimeIndex)
# endif
            IF (Master) WRITE (stdout,10) 'Tangent Linear', TimeIndex
          ELSE
            IF (Master) WRITE (stdout,30) 'Tangent Linear'
          END IF
#endif

#if defined ADJOINT
        CASE (iADM)
          IF (associated(OCEAN(ng)%ad_zeta)) THEN
            S%zeta(is:,js:) => OCEAN(ng)%ad_zeta(is:ie,js:je,           &
     &                                           TimeIndex)
            S%ubar(is:,js:) => OCEAN(ng)%ad_ubar(is:ie,js:je,           &
     &                                           TimeIndex)
            S%vbar(is:,js:) => OCEAN(ng)%ad_vbar(is:ie,js:je,           &
     &                                           TimeIndex)
# ifdef SOLVE3D
            S%t(is:,js:,ks:,ls:) => OCEAN(ng)%ad_t(is:ie,js:je,ks:ke,   &
     &                                             TimeIndex,ls:le)
            S%u(is:,js:,ks:)     => OCEAN(ng)%ad_u(is:ie,js:je,ks:ke,   &
     &                                             TimeIndex)
            S%v(is:,js:,ks:)     => OCEAN(ng)%ad_v(is:ie,js:je,ks:ke,   &
     &                                             TimeIndex)
# endif
            IF (Master) WRITE (stdout,10) 'Adjoint', TimeIndex
          ELSE
            IF (Master) WRITE (stdout,30) 'Adjoint'
          END IF
#endif

#if defined FOUR_DVAR  || \
   (defined HESSIAN_SV && defined BNORM)
        CASE (14, 15)
          IF (associated(OCEAN(ng)%b_zeta)) THEN
            S%zeta(is:,js:) => OCEAN(ng)%b_zeta(is:ie,js:je,            &
     &                                          TimeIndex)
            S%ubar(is:,js:) => OCEAN(ng)%b_ubar(is:ie,js:je,            &
     &                                          TimeIndex)
            S%vbar(is:,js:) => OCEAN(ng)%b_vbar(is:ie,js:je,            &
     &                                           TimeIndex)
# ifdef SOLVE3D
            S%t(is:,js:,ks:,ls:) => OCEAN(ng)%b_t(is:ie,js:je,ks:ke,    &
     &                                            TimeIndex,ls:le)
            S%u(is:,js:,ks:)     => OCEAN(ng)%b_u(is:ie,js:je,ks:ke,    &
     &                                            TimeIndex)
            S%v(is:,js:,ks:)     => OCEAN(ng)%b_v(is:ie,js:je,ks:ke,    &
     &                                            TimeIndex)
# endif
            IF (Master) WRITE (stdout,10) 'b_state', TimeIndex
          ELSE
            IF (Master) WRITE (stdout,30) 'b_state'
          END IF
#endif

#if defined FOUR_DVAR  || \
   (defined HESSIAN_SV && defined BNORM)
        CASE (18)
          IF (associated(OCEAN(ng)%d_zeta)) THEN
            S%zeta => OCEAN(ng)%d_zeta
            S%ubar => OCEAN(ng)%d_ubar
            S%vbar => OCEAN(ng)%d_vbar
# ifdef SOLVE3D
            S%t    => OCEAN(ng)%d_t
            S%u    => OCEAN(ng)%d_u
            S%v    => OCEAN(ng)%d_v
# endif
            IF (Master) WRITE (stdout,20) 'd_state'
          ELSE
            IF (Master) WRITE (stdout,30) 'd_state'
          END IF
#endif

#if defined FOUR_DVAR  || \
   (defined HESSIAN_SV && defined BNORM)
        CASE (10, 11)
          IF (associated(OCEAN(ng)%e_zeta)) THEN
            S%zeta(is:,js:) => OCEAN(ng)%e_zeta(is:ie,js:je,            &
     &                                          TimeIndex)
            S%ubar(is:,js:) => OCEAN(ng)%e_ubar(is:ie,js:je,            &
     &                                          TimeIndex)
            S%vbar(is:,js:) => OCEAN(ng)%e_vbar(is:ie,js:je,            &
     &                                          TimeIndex)
# ifdef SOLVE3D
            S%t(is:,js:,ks:,ls:) => OCEAN(ng)%e_t(is:ie,js:je,ks:ke,    &
     &                                            TimeIndex,ls:le)
            S%u(is:,js:,ks:)     => OCEAN(ng)%e_u(is:ie,js:je,ks:ke,    &
     &                                            TimeIndex)
            S%v(is:,js:,ks:)     => OCEAN(ng)%e_v(is:ie,js:je,ks:ke,    &
     &                                            TimeIndex)
# endif
            IF (Master) WRITE (stdout,10) 'e_state', TimeIndex
          ELSE
            IF (Master) WRITE (stdout,30) 'e_state'
          END IF
#endif

#if defined WEAK_CONSTRAINT || defined IMPULSE || \
    defined FORCING_SV      || defined HESSIAN_FSV
        CASE (7)
          IF (associated(OCEAN(ng)%f_zeta)) THEN
            S%zeta => OCEAN(ng)%f_zeta
            S%ubar => OCEAN(ng)%f_ubar
            S%vbar => OCEAN(ng)%f_vbar
# ifdef SOLVE3D
            S%t    => OCEAN(ng)%f_t
            S%u    => OCEAN(ng)%f_u
            S%v    => OCEAN(ng)%f_v
# endif
            IF (Master) WRITE (stdout,30) 'f_state'
          ELSE
            IF (Master) WRITE (stdout,20) 'f_state'
          END IF
#endif

#if defined WEAK_CONSTRAINT || defined IMPULSE || \
    defined FORCING_SV      || defined HESSIAN_FSV
        CASE (19)
          IF (associated(OCEAN(ng)%f_zetaG)) THEN
            S%zeta(is:,js:) => OCEAN(ng)%f_zetaG(is:ie,js:je,           &
     &                                           TimeIndex)
            S%ubar(is:,js:) => OCEAN(ng)%f_ubarG(is:ie,js:je,           &
     &                                            TimeIndex)
            S%vbar(is:,js:) => OCEAN(ng)%f_vbarG(is:ie,js:je,           &
     &                                           TimeIndex)
# ifdef SOLVE3D
            S%t(is:,js:,ks:,ls:) => OCEAN(ng)%f_tG(is:ie,js:je,ks:ke,   &
     &                                             TimeIndex,ls:le)
            S%u(is:,js:,ks:)     => OCEAN(ng)%f_uG(is:ie,js:je,ks:ke,   &
     &                                             TimeIndex)
            S%v(is:,js:,ks:)     => OCEAN(ng)%f_vG(is:ie,js:je,ks:ke,   &
     &                                             TimeIndex)
# endif
            IF (Master) WRITE (stdout,10) 'fG_state', TimeIndex
          ELSE
            IF (Master) WRITE (stdout,30) 'fG_state'
          END IF
#endif
      END SELECT
!
 10   FORMAT (/,2x,'STATE_ASSIGN     - Work state variables ',          &
     &        'pointers are associated with => ',a,' variables, ',      &
     &        'TimeIndex = ',i0)
 20   FORMAT (/,2x,'STATE_ASSIGN     - Work state variables ',          &
     &        'pointers are associated with => ',a,' variables.')
 30   FORMAT (/,2x,'STATE_ASSIGN     - unallocated ',a,                 &
     &        'state variables.')
!
      RETURN
      END SUBROUTINE state_assign
!     
!-----------------------------------------------------------------------
!  It clears the temporary state, S, associations from the borrowed
!  ROMS state vector pointers.
!
      SUBROUTINE state_unassign (S)
!
      TYPE (state_clone), intent(inout) :: S         ! cloned state
!
!  Deassociate temporary work state, S, variables.
!
      IF (associated(S%zeta)) nullify (S%zeta)
      IF (associated(S%ubar)) nullify (S%ubar)
      IF (associated(S%vbar)) nullify (S%vbar)
#ifdef SOLVE3D
      IF (associated(S%u))    nullify (S%u)
      IF (associated(S%v))    nullify (S%v)
      IF (associated(S%t))    nullify (S%t)
#endif
!
      IF (Master) WRITE(stdout,10)
 10   FORMAT (/,2x,'STATE_UNASSIGN   - Work state variables ',          &
     &        'pointers nullified.',/)
!
      RETURN
      END SUBROUTINE state_unassign
!
      END MODULE state_assign_mod
