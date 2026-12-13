        SUBROUTINE INTEG1B(IMODE,NPTS,Q2OUT)
*******************************************************************************
* This program integrates over the CLAS EG1a target for the external 
* corrections. It uses the subroutine 
*
*      RLEG1B(RADA,RADB,X,Y,Z,THA,PHIA,I)
*
* RADA & RADB are target radiation lengths for 
* EG1 target before (RADB) and after (RADA) scattering.
*
* (THA,PHIA) are the horizontal and vertical angles in radians 
*  for scattered electrons. PHIA is zero at positive x axis and 
*  goes in clockwise direction. THETA is 0 at downstream Z and 
* goes in counterclockwise dirextion.
*
* (X,Y,Z) defines the scattering point in cm.  The EG1 Proton
* and deuteron targets are centered at -55.0 cm in Z.  
* 
* Z is defined as downstream, X is to the left and Y straight up
*
* I = 1(ND3 target)
*     2(NH3 target)
*     3(carbon target)
*     4(empty target)
*      
* IMODE defines the integration space
*        =1 Use center of target to represent integration space.
*         2 Integration over z of the target only.
*         3 Integrate over raster area at z=target center.
*         4 Full integration over target: VERY CPU consuming.
*
* Based on T.J. Liu's radlength.f subroutine written for the 
* E143 target model from May94. Modified by  Al Tobias Jun97
* RADA was rewritten to fit the HallB target system.
* April 2000 RHF
**************************************************************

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
     >        THET, RAD, DR, RMAX/0.7D0/, ANGLE,
     >        SIGRUSAVE(50), SIGRPSAVE(50), SIGRUNTSAVE(50),
     >        TBSAVE(50), TASAVE(50), SIGRUNT, SIGRUNTTOT,
     >        XTARG, YTARG, ELLCUT,
     >        chamberl, zcenter
c-kag added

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

       chamberl = 1.0D0
       zcenter = -55.0D0
ckag	test change
ckag       zcenter = zcenter - 0.5D0
c      chamber length in z and  target center in z (all in cm)
c      RMAX is the raster radius in cm (chamber radius is 0.73 cm)


       I=2
       IF(TARG.EQ.'ND3') I = 1

       IF(IMODE.EQ.1) THEN
         CALL RLEG1B(TA,TB,0.D0,0.D0,zcenter, THET,0.D0,I)

         CALL RADCROSS(TB,TA,SIGRU,SIGRUNT,SIGRP)
 
         PP_SIGRADA(NPTS) = SIGRU
         PP_SIGRADANOTAIL(NPTS) = SIGRUNT
         PP_SIGRADP(NPTS) = SIGRP
       ELSEIF(IMODE.EQ.2) THEN
         TLEN = chamberl/FLOAT(NZSTEP)
         DO IS = 1,NZSTEP
           Z = zcenter - chamberl/2.0D0 + TLEN/2.D0 + FLOAT(IS-1)*TLEN
           CALL RLEG1B(TA,TB,0.D0,0.D0,Z, THET,0.D0,I)
  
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
         TLEN = chamberl/FLOAT(NZSTEP)
         NPTAREA = 0.D0
         DO IS = 1,NZSTEP
           Z = zcenter - chamberl/2.0D0 + TLEN/2.D0 + FLOAT(IS-1)*TLEN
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
               CALL RLEG1B(TA,TB,xtarg,ytarg,Z,THET,0.D0,I)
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
55           ENDDO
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
