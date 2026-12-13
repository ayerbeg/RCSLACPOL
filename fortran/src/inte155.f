        SUBROUTINE INTE155(IMODE,NPTS,Q2OUT)
*******************************************************************************
* This program integrates over the E143 target for the external 
* corrections. It uses the subroutine 
* RLE155(RADA,RADB,R,Z,PHIB,THA,PHIA,I,J,K,PCOIL,DCOIL)
*
* (THA,PHIA) are the horizontal and vertical angles for
*  scattered electrons. 
*
* (R,Z,PHIB) defines the scattering point. 
*
* I = 1(LID target)
*     2(NH3 target)
*     3(small carbon target)
*     4(large carbon target)
*     5(small beryllium target) 
*     6(large beryllium target)
*
* J = 1(2.75deg)
*     2(5.5deg)
*     3(10.5deg)
*
* K = 1(tailpiece#3, 0.005" AL windows)
*     2(tailpiece#2, 0.003" AL windows)	
*
* PCOIL = 1(none)
*         2(Al straight)
*         3(CuNi straight)
*         4(Al loop)
*         5(CuNi loop)
*
* DCOIL = 1(none)
*         2(Al)
*         3(CuNi)
*
* IMODE defines the integration space
*        =1 Use center of target to represent integration space.
*         2 Integration over z of the target only.
*         3 Integrate over raster area at z=target center.
*         4 Full integration over target: VERY CPU consuming.
*
* LMS, 6/16/97.
* 11/97, LMS. Modified to apply elliptical target cut to 10 degree because of 
*        large RL
*
*******************************************************************************

       IMPLICIT NONE
       INCLUDE 'radcon.inc'
       INCLUDE 'radvarfix.inc'
       INCLUDE 'instruct.inc'
       INCLUDE 'prinplot.inc'
       
       LOGICAL EXTFLAG, SAVE, frwOK
       INTEGER NPTS, IS, NEXT, IMODE, I, J, K, L,
     >         PCOIL, DCOIL, IR, NPT, IPT, NPTTOT, NPTAREA,
     >         LSAVE, NZSTEP/10/, NRSTEP/7/, IDEN/8/
       REAL*8 TA, TLEN, Z, SIGRU, SIGRP, Q2OUT,
     >        SANSWER, SIGRUTOT, SIGRPTOT, SIGMAR, MULT, 
     >        THET, RAD, DR, RMAX/1.2D0/, ANGLE,
     >        SIGRUSAVE(50), SIGRPSAVE(50), SIGRUNTSAVE(50),
     >        TBSAVE(50), TASAVE(50), SIGRUNT, SIGRUNTTOT,
     >        XTARG, YTARG, ELLCUT
       REAL*8 XSHIFT/0.D0/, YSHIFT/0.D0/
       REAL*8 TB/0.026D0/, TA2/0.047D0/, TA5/0.040D0/  !E155

       COMMON /INFO/EXTFLAG,NEXT

       SIGRUTOT = 0.D0
       SIGRUNTTOT = 0.D0
       SIGRPTOT = 0.D0
       NEXT = NPTS

       FL_POL = .TRUE.
       FL_UNPOL = .TRUE.
       EXTFLAG = .FALSE.          !turn off momentarily.
       SANSWER = SIGMAR(E,EP,THETAD)
       Q2OUT = Q2
       EXTFLAG = .TRUE.
       NEXT = 500


! Check spectrometer angles. 
       TA = 0.044D0
       IF(THETAD.GT.2.D0.AND.THETAD.LT.3.5D0) THEN
         J = 1
         THET = -THETAR
         TA = TA2
       ELSEIF(THETAD.GT.4.5D0.AND.THETAD.LT.6.5D0) THEN
         J = 2
         THET = THETAR
         TA = TA5
       ELSEIF(THETAD.GT.7.5D0.AND.THETAD.LT.13.5D0) THEN
         J = 3
         THET = -THETAR
         TA = TA5
       ENDIF

       I=2
ckag       IF(TARG.EQ.'ND3') I = 1
       IF(TARG.EQ.'ND3'.or.TARG.EQ.'LID') I = 1
       K = 2
       PCOIL = 2
       DCOIL = 2 

       IF(IMODE.EQ.1) THEN
         CALL RLE155(TA,TB,0.D0,1.5D0,0.D0,THET,0.D0,     ! pkg: B20, was 0. (REAL*4 literal for the REAL*8 argument PHIA)
     >        XSHIFT,YSHIFT,I,J,K,PCOIL,DCOIL)

         CALL RADCROSS(TB,TA,SIGRU,SIGRUNT,SIGRP)
 
         PP_SIGRADA(NPTS) = SIGRU
         PP_SIGRADANOTAIL(NPTS) = SIGRUNT
         PP_SIGRADP(NPTS) = SIGRP
       ELSEIF(IMODE.EQ.2) THEN
         TLEN = 3.D0/FLOAT(NZSTEP)
         DO IS = 1,NZSTEP
           Z = TLEN/2.D0 + FLOAT(IS-1)*TLEN
           CALL RLE155(TA,TB,0.D0,Z,0.D0,THET,0.D0,     ! pkg: B20, was 0. (REAL*4 literal for the REAL*8 argument PHIA)
     >          XSHIFT,YSHIFT,I,J,K,PCOIL,DCOIL)
  
           CALL RADCROSS(TB,TA,SIGRU,SIGRUNT,SIGRP)

           SIGRUTOT = SIGRUTOT + SIGRU
           SIGRUNTTOT = SIGRUNTTOT + SIGRUNT
           SIGRPTOT = SIGRPTOT + SIGRP
         ENDDO
         PP_SIGRADA(NPTS) = SIGRUTOT/FLOAT(NZSTEP)
         PP_SIGRADANOTAIL(NPTS) = SIGRUNTTOT/FLOAT(NZSTEP)
         PP_SIGRADP(NPTS) = SIGRPTOT/FLOAT(NZSTEP)
       ELSEIF(IMODE.GE.3) THEN
         IF(IMODE.EQ.3) NZSTEP = 1
         TLEN = 3.D0/FLOAT(NZSTEP)
         NPTAREA = 0.D0
         DO IS = 1,NZSTEP
           Z = TLEN/2.D0 + FLOAT(IS-1)*TLEN
           LSAVE = 0
           DR = RMAX/FLOAT(NRSTEP - 1)
           NPTTOT = 1 + IDEN*((NRSTEP-1)*NRSTEP)/2
           DO IR = 1,NRSTEP
             RAD = FLOAT(IR-1)*DR
             NPT = 1
             IF(IR.GT.1) NPT = IDEN*(IR-1)
             DO IPT = 1,NPT
               ANGLE = 2.D0*PI*FLOAT(IPT-1)/FLOAT(NPT)
               XTARG = RAD*COS(ANGLE)
               YTARG = RAD*SIN(ANGLE)
! Apply elliptical cut for -Xtarg, 10.5 degree spectrometer.
               IF(J.EQ.3) THEN
                 ELLCUT = (XTARG/0.8D0)**2 + (YTARG/1.2D0)**2
                 IF(XTARG.LT.0.D0.AND.ELLCUT.GE.1.D0) GO TO 55
               ENDIF
               CALL RLE155(TA,TB,RAD,Z,ANGLE,THET,0.D0,     ! pkg: B20, was 0. (REAL*4 literal for the REAL*8 argument PHIA)
     >              XSHIFT,YSHIFT,I,J,K,PCOIL,DCOIL)
               NPTAREA = NPTAREA + 1
               DO L = 1, LSAVE
                 IF(ABS(TBSAVE(L)-TB).LT.0.00001.AND.
     >              ABS(TASAVE(L)-TA).LT.0.00001) THEN
                   SIGRU = SIGRUSAVE(L)
                   SIGRUNT = SIGRUNTSAVE(L)
                   SIGRP = SIGRPSAVE(L)
                   SAVE = .FALSE.
                   GO TO 50
                 ENDIF
               ENDDO

               SAVE = .TRUE.

               CALL RADCROSS(TB,TA,SIGRU,SIGRUNT,SIGRP)

50             SIGRUTOT = SIGRUTOT + SIGRU
               SIGRUNTTOT = SIGRUNTTOT + SIGRUNT
               SIGRPTOT = SIGRPTOT + SIGRP
               IF(SAVE) THEN
                 IF(LSAVE.LT.50) LSAVE = LSAVE + 1
                 TBSAVE(LSAVE) = TB
                 TASAVE(LSAVE) = TA
                 SIGRUSAVE(LSAVE) = SIGRU
                 SIGRUNTSAVE(LSAVE) = SIGRUNT
                 SIGRPSAVE(LSAVE) = SIGRP
               ENDIF
55               continue
!55           ENDDO
              ENDDO
           ENDDO
         WRITE(6,'('' LSAVE= '',i3)')LSAVE
         ENDDO
         PP_SIGRADA(NPTS) = SIGRUTOT/FLOAT(NPTAREA)
         PP_SIGRADANOTAIL(NPTS) = SIGRUNTTOT/FLOAT(NPTAREA)
         PP_SIGRADP(NPTS) = SIGRPTOT/FLOAT(NPTAREA)

       ENDIF
       RETURN
       END
*******************************************************************************
