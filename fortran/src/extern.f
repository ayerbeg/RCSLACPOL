*******************************************************************************
* File: extern.f, contains two external RC calculation programs.
* EXTERN1 is for special case where TA=0.0
* EXTERN2 is for full integration for given TA, and TB
*******************************************************************************


       SUBROUTINE EXTERN1(TA,ANSWER)
*******************************************************************************
* This subroutine calculates externally radiated cross sections for the case 
* where the target thickness before scattering (TB) is negligible.
* 
* This is done by calculating a convolution integral over
* dEP where the integrand is:
*    SIGMAR(E0,EP)*I(EP,EPFINAL,TA)
* TA is the total target radiation length (units of rl) after scattering.  
* I is the energy loss probability distribution given by ELOSS_PROB.
* ANSWER is the result of the integration.
* E0 is the beam energy.
* EPFINAL is the final(measured) scattered momentum.
* SIGMAR = internally radiated cross section function.
*
* The limits of integration for E' are EPFINAL to Ep_elastic(E)
* However:
* The probabilty function cannot be evaluated at the point I(E,E,T) because
* it diverges here. So, to avoid integration problems, the integral is
* divided into two parts. The first part is the integral evaluated from
* EPFINAL + DELTA to Ep_elastic(E). The second part is the analytically
* integrated part from EPFINAL to EPFINAL + DELTA.
*
* !!!!! It is assumed that the common KINLIST is filled before this routine 
* !!!!! is called. 
* 4/94, LMS.
*******************************************************************************
       IMPLICIT NONE
       INCLUDE 'instruct.inc'

       INTEGER NOK, NBAD
       REAL*8 TA, ANSWER, E0, EPFINAL, THETA, E, Z, TBB, TAA
       REAL*8 DELTA, W2, FZ, BZ, SIN2, IB
       REAL*8 PI/3.141592654D0/
       REAL*8 BT, GAMFAC, GAMMA, EPS1, PROB_EP, NORM, EPMAX
       REAL*8 EPMIN, PROBTOT_EP, SIGNOM, SIGMAR, I1, I2
       REAL*8 EPSS/5.D-5/
       REAL*8 H1/0.01D0/
       REAL*8 HMIN/1.0D-30/
       REAL*8 MP/0.938272D0/
       REAL*8 ELOSS_PROB, XCUT, W2CUT

       LOGICAL FL_ION/.FALSE./ 
       COMMON /KINLIST/E0, EPFINAL, THETA, E, Z,XCUT
       COMMON /KINLIST2/ DELTA, W2, TBB, TAA
       COMMON /B_ELOSS/ FZ, BZ
       EXTERNAL RKQC_EX1, BINTE, EXTERNI2

       TBB = 0.D0
       TAA = TA
       DELTA = 0.01D0         !Nominal
       IF(DELTEST) DELTA = 0.05D0

       SIN2 = (SIN(THETA*PI/360.D0))**2

! Call once to define Z dependnet variables
       IB = ELOSS_PROB(E0,EPFINAL,TA,Z,FL_ION)


! PROB_EP is the analytically calculated integral of I(E',EPFINAL,TA) 
! for E':EPFINAL to EPFINAL+DELTA
       BT = BZ*TA
       GAMFAC = 1.D0/GAMMA(1.D0 + BT)
       EPS1 = DELTA/EPFINAL
       PROB_EP = GAMFAC*(EPS1**(BT))*( (1.D0 - BT*EPS1/
     >       (1.D0 + BT))*(1.D0 + FZ)  + 3.D0*BT*EPS1*EPS1/
     >       (4.D0*(2.D0 + BT)))
       NORM = GAMFAC*( (1.D0 - BT/(1.D0 + BT))*(1.D0 + FZ)
     >        + 3.D0*BT/(4.D0*(2.D0 + BT)))
       PROB_EP = PROB_EP/NORM

       EPMAX = E0/(1.D0 + (2.D0*E0/MP)*SIN2)
       EPMIN = EPFINAL
       EPS1 = (EPMAX - EPMIN)/EPFINAL
       PROBTOT_EP = GAMFAC*(EPS1**(BT))*( (1.D0 - BT*EPS1/
     >       (1.D0 + BT))*(1.D0 + FZ)  + 3.D0*BT*EPS1*EPS1/
     >       (4.D0*(2.D0 + BT)))
       PROBTOT_EP = PROBTOT_EP/NORM

! I1 is the analytically evaluated integral between the limits 
! E':EPFINAL to EPFINAL+DELTA. It is estimated for this bin assuming
! that SIGMAR can be evaluated at the nominal kinematics and pulled
! outside the integral.
       SIGNOM = SIGMAR(E0,EPFINAL,THETA)
       I1 = SIGNOM*PROB_EP

! I2 is the integral evaluated between the limits EPFINAL+DELTA to 
! Ep_elastic. 
       EPMAX = E0/(1.D0 + (2.D0*E0/MP)*SIN2)
       W2CUT = MP*MP + (1.D0/XCUT - 1.D0)*
     >     (4.D0*E0*E0*SIN2/(1.D0 + 2.D0*E0*SIN2/(MP*XCUT)))
       IF(.NOT.TAIL_ON) EPMAX = (MP*MP + 2.D0*MP*E0 - 
     >        W2CUT)/(2.D0*MP + 4.D0*E0*SIN2)
       EPMIN = EPFINAL + DELTA
       I2 = 0.D0
       IF(EPMAX.GT.EPMIN) CALL ODEINT_EX1(I2,1,EPMIN,EPMAX,
     >     EPSS,H1,HMIN,NOK,NBAD,EXTERNI2,RKQC_EX1) 
       

       ANSWER = I1 + I2
c      WRITE(6,'(4(1PE13.5))') I1,I2,SIGNOM,I1+I2

       RETURN
       END
*******************************************************************************


       SUBROUTINE EXTERN2(TB,TA,ANSWER)
*******************************************************************************
* This subroutine calculates externally radiated cross sections.
* This is done by calculating a double convolution integral over
* dE and dEP where the integrand is:
*    I(E0,E,TB)*SIGMAR(E,EP)*I(EP,EPFINAL,TA)
* TB is the total target radiation length (units of rl) before scattering.  
* TA is the total target radiation length (units of rl) after scattering.  
* I is the energy loss probability distribution given by ELOSS_PROB.
* ANSWER is the result of the double integration.
* E0 is the initial energy.
* EPFINAL is the final(measured) scattered momentum.
* SIGMAR = internally radiated cross section function.
* This routine is called by EXT1 which decides how to integrate over target.
*
* The limits of integration for E are E_elastic to E0.
* The limits of integration for E' are EPFINAL to Ep_elastic(E)
* However:
* The probabilty function cannot be evaluated at the point I(E,E,T) because
* it diverges here. So, to avoid integration problems, the integral is
* divided into parts. The double integral has integration limits given
* by E: E_elastic to E0 - DELTA and E': EFINAL + DELTA to Ep_elastic(E).
* The remaining pieces are reduced to single integrations, and the total
* probability for the bin of size DELTA is calculated analytically. 
*
* !!!!! It is assumed that the common KINLIST is filled before this routine 
* !!!!! is called. 
* 4/94, LMS.
*******************************************************************************
       IMPLICIT NONE
       INCLUDE 'instruct.inc'

       INTEGER NOK, NBAD, NLVL
       REAL*8 TA, TB, ANSWER, E0, EPFINAL, THETA
       REAL*8 ALITTLE/1.0D-14/
       REAL*8 EPS/3.D-6/
       REAL*8 EPSS/5.D-5/
       REAL*8 H1/0.01D0/ 
       REAL*8 HMIN/1.0D-30/
       REAL*8 MP/0.938272D0/
       REAL*8 TBB, TAA, MID, SIN2
       REAL*8 E, Z, DELTA, FZ, EPS1, GAMFAC, GAMMA, DE
       REAL*8 SIGMAR, SIGMARNEW, BT, SIGNOM, TEST, DUM, BZ
       REAL*8 PI/3.141592654D0/
       REAL*8 MPITHR/1.1518568D0/
       REAL*8 IB, ELOSS_PROB, I1, I2, I3, I4
       REAL*8 I44, I444, PROB_E, PROB_EP, EMIN, EMAX, EPMIN, EPMAX
       REAL*8 W2MIN, W2MAX, W2, W2CUT1/1.0D0/, W2CUT2, PROBTOT_E
       REAL*8 PROBTOT_EP, NORM, DELTA2, XCUT, W2CUT

       LOGICAL FL_ION/.FALSE./ 
       COMMON /KINLIST/E0, EPFINAL, THETA, E, Z, XCUT
       COMMON /KINLIST2/ DELTA, W2, TBB, TAA
       COMMON /B_ELOSS/ FZ, BZ
       EXTERNAL RKQC_EX1, BINTE, EXTERNI2, EXTERNI3, EXTERNI4

!test
c       TB = 0.00001D0
c       TA = 0.00001D0

       TBB = TB
       TAA = TA
       DELTA = 0.01D0         !Nominal
       IF(DELTEST) DELTA = 0.05D0
!Delta2 used to avoid problems when super close to elastic peak
C       DELTA2 = 1.D-7
       DELTA2 = 1.D-5

       SIN2 = (SIN(THETA*PI/360.D0))**2

! Call once to define Z dependnet variables
       IB = ELOSS_PROB(E0,E0/2.D0,TB,Z,FL_ION)

! PROB_E is the analytically calculated integral of I(E0,E,TB) 
! for E:E0-DELTA to E0
       BT = BZ*TB
       GAMFAC = 1.D0/GAMMA(1.D0 + BT)
       EPS1 = DELTA/E0 
       PROB_E = GAMFAC*(EPS1**(BT))*( (1.D0 - BT*EPS1/
     >        (1.D0 + BT))*(1.D0 + FZ)  + 3.D0*BT*EPS1*EPS1/
     >        (4.D0*(2.D0 + BT)))
       NORM = GAMFAC*( (1.D0 - BT/(1.D0 + BT))*(1.D0 + FZ)
     >        + 3.D0*BT/(4.D0*(2.D0 + BT)))
       PROB_E = PROB_E/NORM

       EMAX = E0
       EMIN = EPFINAL/(1.D0 - (2.D0*EPFINAL/MP)*SIN2)
       EPS1 = (EMAX - EMIN)/E0 
       PROBTOT_E = GAMFAC*(EPS1**(BT))*( (1.D0 - BT*EPS1/
     >        (1.D0 + BT))*(1.D0 + FZ)  + 3.D0*BT*EPS1*EPS1/
     >        (4.D0*(2.D0 + BT)))
       PROBTOT_E = PROBTOT_E/NORM

! PROB_EP is the analytically calculated integral of I(E',EPFINAL,TB) 
! for E':EPFINAL to EPFINAL+DELTA
       BT = BZ*TA
       GAMFAC = 1.D0/GAMMA(1.D0 + BT)
       EPS1 = DELTA/EPFINAL
       PROB_EP = GAMFAC*(EPS1**(BT))*( (1.D0 - BT*EPS1/
     >       (1.D0 + BT))*(1.D0 + FZ)  + 3.D0*BT*EPS1*EPS1/
     >       (4.D0*(2.D0 + BT)))
       NORM = GAMFAC*( (1.D0 - BT/(1.D0 + BT))*(1.D0 + FZ)
     >        + 3.D0*BT/(4.D0*(2.D0 + BT)))
       PROB_EP = PROB_EP/NORM

       EPMAX = E0/(1.D0 + (2.D0*E0/MP)*SIN2)
       EPMIN = EPFINAL
       EPS1 = (EPMAX - EPMIN)/EPFINAL
       PROBTOT_EP = GAMFAC*(EPS1**(BT))*( (1.D0 - BT*EPS1/
     >       (1.D0 + BT))*(1.D0 + FZ)  + 3.D0*BT*EPS1*EPS1/
     >       (4.D0*(2.D0 + BT)))
       PROBTOT_EP = PROBTOT_EP/NORM

! I1 is the double integral evaluated between the limits E:E0-DELTA to E0
! and E':EPFINAL to EPFINAL+DELTA. It is estimated for this bin assuming
! that SIGMAR can be evaluated at the nominal kinematics and pulled
! outside the integral. 
       SIGNOM = SIGMAR(E0,EPFINAL,THETA)
       I1 = SIGNOM*PROB_E*PROB_EP

! I2 is the double integral evaluated between the limits E:E0-DELTA to E0
! and E':EPFINAL+DELTA to Ep_elastic(E0). By treating the E integration as 
! for the I1 calculation, the double integral is reduced to a single integral.
       EPMAX = E0/(1.D0 + (2.D0*E0/MP)*SIN2) - DELTA2
       W2CUT = MP*MP + (1.D0/XCUT - 1.D0)*
     >     (4.D0*E0*E0*SIN2/(1.D0 + 2.D0*E0*SIN2/(MP*XCUT)))
       IF(.NOT.TAIL_ON) EPMAX = (MP*MP + 2.D0*MP*E0 - 
     >        W2CUT)/(2.D0*MP + 4.D0*E0*SIN2)
       EPMIN = EPFINAL + DELTA
       I2 = 0.D0
c       IF(EPMAX.GT.EPMIN) CALL ODEINT_EX1(I2,1,EPMIN,EPMAX,
c     >     EPSS,H1,HMIN,NOK,NBAD,EXTERNI2,RKQC_EX1) 
c Replace with faster integration routine
       IF(EPMAX.GT.EPMIN) CALL QUADMO3(I2,EXTERNI2,EPMIN,EPMAX,
     >                     EPSS,NLVL)
       I2 = I2*PROB_E
       

! I3 is the double integral evaluated between the limits 
! E:E_elastic to E0-DELTA and E':EPFINAL to EPFINAL+DELTA. By treating 
! the E' integration as for the I1 calculation, the double integral is 
! reduced to a single integral.
       EMAX = E0 - DELTA
       EMIN = EPFINAL/(1.D0 - (2.D0*EPFINAL/MP)*SIN2) + DELTA2

       W2CUT = MP*MP + (1.D0/XCUT - 1.D0)*
     >     (4.D0*EPFINAL*EPFINAL*SIN2)/
     >     (1.D0 - 2.D0*EPFINAL*SIN2/(MP*XCUT))

       IF(.NOT.TAIL_ON) EMIN = (W2CUT - MP*MP + 
     >       2.D0*MP*EPFINAL)/(2.D0*MP - 4.D0*EPFINAL*SIN2)
       I3 = 0.D0
       IF(EMAX.GT.EMIN.AND.PROB_EP.GT.0.001D0) THEN
           DE = (EMAX - EMIN)/10.D0
C QUADMO doesn't work well here so use ODEINT.
C Integrate in reverse order for improved accuracy.
           CALL ODEINT_EX1(I3,1,EMAX,EMIN,EPSS,
     >                     H1,HMIN,NOK,NBAD,EXTERNI3,RKQC_EX1)
       ENDIF
 
       I3 = -(I3*PROB_EP)

! I4 is the double integral evaluated between the limits 
! E:E_elastic to E0-DELTA and E':EPFINAL+DELTA to Ep_elastic(E0).
! This is the cpu eating integral. In an attempt to produce a faster
! integration, the integration over DEDE' has been converted to one 
! over DW2DQ2 where W2 is the missing mass, and Q2 is the four-momentum
! transfer squared.
       W2MIN = MP*MP + DELTA2
       W2MAX = MP*MP + 2.D0*MP*( (E0 - DELTA) - (EPFINAL + DELTA))
     >         -4.D0*(E0 - DELTA)*(EPFINAL + DELTA)*SIN2
       W2CUT = MP*MP + (1.D0/XCUT - 1.D0)*
     >     (4.D0*EPFINAL*EPFINAL*SIN2)/
     >     (1.D0 - 2.D0*EPFINAL*SIN2/(MP*XCUT))

       IF(.NOT.TAIL_ON) W2MIN = W2CUT

       I4 = 0.D0
       I44 = 0.D0
       I444 = 0.D0
! QUADMO doesn't work well here so use ODEINT.
! Split integration in parts with tighter eps for "steep" part.
       IF(EXTPEAKING) THEN
         I4 = I2*I3/I1
       ELSE
         IF(W2CUT1.LT.W2MAX) THEN
           CALL ODEINT_EX1(I4,1,W2MIN,W2CUT1,EPS,H1,
     >            HMIN,NOK,NBAD,EXTERNI4,RKQC_EX1)
           CALL ODEINT_EX1(I44,1,W2CUT1,W2MAX,EPSS,H1,
     >            HMIN,NOK,NBAD,EXTERNI4,RKQC_EX1)
         ELSE
           CALL ODEINT_EX1(I4,1,W2MIN,W2MAX,EPS,H1,
     >            HMIN,NOK,NBAD,EXTERNI4,RKQC_EX1)
         ENDIF
        ENDIF

       I4 = I4 + I44 

       ANSWER = I1 + I2 + I3 + I4
c      WRITE(6,'(6(1PE13.5))') I1,I2,I3,I4,
c    >        SIGNOM,I1+I2+I3+I4

       RETURN
       END
*******************************************************************************

       SUBROUTINE EXTERNI2(EPVAR,DUM,ANSWER)
*******************************************************************************
* 4/94, LMS.
*******************************************************************************
       IMPLICIT NONE
       INTEGER NOK, NBAD
       REAL*8 ANSWER, EPVAR, DUM, E0, EPFINAL, THETA, E
       REAL*8 MP/0.938272D0/
       REAL*8 EP, IB, TB, TA, ELOSS_PROB, Z
       REAL*8 SIGMAR, SIGMARNEW, FZ, BT, SIGNOM, XCUT
       REAL*8 DELTA, W2

       COMMON /KINLIST/E0, EPFINAL, THETA, E, Z, XCUT
       COMMON /KINLIST2/ DELTA, W2, TB, TA
       COMMON /B_ELOSS/ FZ, BT
       LOGICAL FL_ION/.FALSE./

       EP = EPVAR
       SIGNOM = SIGMAR(E0,EP,THETA)
       IB = ELOSS_PROB(EP,EPFINAL,TA,Z,FL_ION)
       ANSWER = IB*SIGNOM
c       write(6,*) e0,ep,theta,signom,ib

       RETURN
       END
*******************************************************************************

       SUBROUTINE EXTERNI3(EVAR,DUM,ANSWER)
*******************************************************************************
* 4/94, LMS.
*******************************************************************************
       IMPLICIT NONE
       INCLUDE 'instruct.inc'
       INTEGER NOK, NBAD
       REAL*8 ANSWER, EVAR, DUM, E0, EPFINAL, THETA, E
       REAL*8 MP/0.938272D0/
       REAL*8 EP, IB, TB, TA, ELOSS_PROB, Z
       REAL*8 SIGMAR, SIGMARNEW, FZ, BT, SIGNOM, D, PB
       REAL*8 DEPOLARIZATION, XCUT, DELTA, W2

       COMMON /KINLIST/E0, EPFINAL, THETA, E, Z,XCUT
       COMMON /KINLIST2/ DELTA, W2, TB, TA
       COMMON /B_ELOSS/ FZ, BT
       LOGICAL FL_ION/.FALSE./

       E = EVAR
       SIGNOM = SIGMAR(E,EPFINAL,THETA)
       IB = ELOSS_PROB(E0,E,TB,Z,FL_ION)
       D = DEPOLARIZATION(E0,E,Z)
       PB = 1.D0 - D
       ANSWER = IB*SIGNOM
       IF(FL_POL.AND.DEPOL) ANSWER = ANSWER*PB

       RETURN
       END
*******************************************************************************

       SUBROUTINE EXTERNI4(W2VAR,DUM,ANSWER)
*******************************************************************************
* 4/94, LMS.
*******************************************************************************
       IMPLICIT NONE
       INCLUDE 'instruct.inc'
       INTEGER NOK, NBAD, NLVL
       REAL*8 ANSWER, W2VAR, DUM, E0, EPFINAL, THETA, E,
     >        MP/0.938272D0/, W2, IB, TB, TA, Z, I5, DELTA,
     >        EPS/5.D-5/, H1/0.01D0/, HMIN/1.0D-30/, Q2MIN, Q2MAX,
     >        PI/3.141592654D0/, SIN2, ENERGY, EPRIME, Q2CUT,
     >        ALITTLE/1.0D-14/, XCUT

       COMMON /KINLIST/E0, EPFINAL, THETA, E, Z, XCUT
       COMMON /KINLIST2/ DELTA, W2, TB, TA
       EXTERNAL RKQC_EX2, EXTERNI5

       W2 = W2VAR
       SIN2 = (SIN(THETA*PI/360.D0))**2
       ENERGY = E0 - DELTA
       EPRIME = EPFINAL + DELTA

       I5 = 0.D0
       Q2MIN = (MP*MP - 2.D0*MP*EPRIME - W2)/
     >         (1.D0 - MP/(2.D0*EPRIME*SIN2))
       Q2MAX = (MP*MP + 2.D0*MP*ENERGY - W2)/
     >         (1.D0 + MP/(2.D0*ENERGY*SIN2))

       IF(.NOT.TAIL_ON) THEN
         Q2CUT = (W2 - MP*MP)/(1.D0/XCUT - 1.D0)
         IF(Q2CUT.LT.Q2MAX) Q2MAX = Q2CUT
       ENDIF


C       IF(ABS(Q2MAX-Q2MIN).GT.ALITTLE) CALL ODEINT_EX2(I5,1,
C     >     Q2MIN,Q2MAX,EPS,H1,HMIN,NOK,NBAD,EXTERNI5,RKQC_EX2) 

       IF(ABS(Q2MAX-Q2MIN).GT.ALITTLE) CALL QUADMO4(I5,
     >       EXTERNI5,Q2MIN,Q2MAX,EPS,NLVL)
       ANSWER = I5

       RETURN
       END
*******************************************************************************

       SUBROUTINE EXTERNI5(Q2VAR,DUM,ANSWER)
*******************************************************************************
* 4/94, LMS.
*******************************************************************************
       IMPLICIT NONE
       INCLUDE 'instruct.inc'
       INTEGER NOK, NBAD
       REAL*8 ANSWER, Q2VAR, DUM, E0, EPFINAL, THETA, E
       REAL*8 MP/0.938272D0/
       REAL*8 EP, IB_E, IB_EP, TB, TA, ELOSS_PROB
       REAL*8 Z, SIGMAR, SIGMARNEW, DELTA, FZ, BT, SIGNOM, W2, Q2
       REAL*8 SIN2, JACOBIAN, BB, CC, ROOT
       REAL*8 PI/3.141592654D0/ 
       REAL*8 DEPOLARIZATION, D, PB, XCUT

       COMMON /KINLIST/E0, EPFINAL, THETA, E, Z, XCUT
       COMMON /KINLIST2/ DELTA, W2, TB, TA
       COMMON /B_ELOSS/ FZ, BT
       LOGICAL FL_ION/.FALSE./

       Q2 = Q2VAR
       SIN2 = (SIN(THETA*PI/360.D0))**2
       BB = (W2 + Q2 - MP*MP)/(2.D0*MP)
       CC = Q2/(4.D0*SIN2)
       ROOT = SQRT(BB*BB + 4.D0*CC)
       JACOBIAN = 8.D0*MP*SIN2*ROOT
       E  = 0.5D0*(BB + ROOT)
       EP = 0.5D0*(-BB + ROOT)

       SIGNOM = SIGMAR(E,EP,THETA)
       IB_E  = ELOSS_PROB(E0,E,TB,Z,FL_ION)
       IB_EP = ELOSS_PROB(EP,EPFINAL,TA,Z,FL_ION)
       D = DEPOLARIZATION(E0,E,Z)
       PB = 1.D0 - D
       ANSWER = IB_E*IB_EP*SIGNOM/JACOBIAN
       IF(FL_POL.AND.DEPOL) ANSWER = ANSWER*PB

       RETURN
       END
*******************************************************************************

       SUBROUTINE BINTE(ENVAR,DUM,ANSWER)
       REAL*8 ENVAR, DUM, ANSWER, E0, EPFINAL, THETA, E
       REAL*8 TB, TA, Z, IB, XCUT, DELTA, W2, ELOSS_PROB

       logical FL_ION

       COMMON /KINLIST/E0, EPFINAL, THETA, E, Z, XCUT
       COMMON /KINLIST2/ DELTA, W2, TB, TA

       IB = ELOSS_PROB(E0,ENVAR,TB,Z,FL_ION)
       ANSWER = IB
       RETURN
       END
*******************************************************************************

       SUBROUTINE BINTP(EPVAR,DUM,ANSWER)
       REAL*8 EPVAR, DUM, ANSWER, E0, EPFINAL, THETA, E
       REAL*8 TB, TA, Z, IB
       REAL*8 MP/0.938272D0/
       REAL*8 PI/3.141592654D0/
       REAL*8 EPMAX, XCUT, DELTA, W2, ELOSS_PROB
       REAL*8 ALITTLE/1.D-13/

       logical FL_ION

       COMMON /KINLIST/E0, EPFINAL, THETA, E, Z, XCUT
       COMMON /KINLIST2/ DELTA, W2, TB, TA

       IB = ELOSS_PROB(EPVAR,EPFINAL,TB,Z,FL_ION)
       ANSWER = IB
       RETURN
       END
*******************************************************************************
