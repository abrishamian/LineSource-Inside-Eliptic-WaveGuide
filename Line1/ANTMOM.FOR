c         ******************************************************************
c         *  ELECTRIC LINE SOURCE INSIDE A METALIC ELLIPTIC CYLINDER WITH   *
c         *    METHOD = MOM                                                 *
c         *                                                                 *
c         *******************************************************************
C**************************************************************************
C                 FIELD COMPUTATION BY METHOD OF MOMENT
C                          R. HARRINGTON 
C**************************************************************************
	PROGRAM MMZCYLIN
	IMPLICIT NONE
	INTEGER MAX
	PARAMETER(MAX = 1000)
	REAL*8 X(MAX),Y(MAX),A,B,DPH,RMN,W,DL(MAX),DC,X1,Y1
	COMPLEX*16 G(MAX,MAX+1),CJS(MAX),JC,RES,CYBESRH0,EZ1,EZ2
	REAL*8 PI,U0,LAMBDA,BETA,FR,R,A1,B1,C,I0,X0,Y0
	INTEGER NCELL,I,M,N,IU,ID
	COMMON/AB/A,B
	EXTERNAL CYBESRH0
	print*,'                                                   '
      print*,'     ษออออออออออออออออออออออออออออออออออออออออออป  '
      print*,'     บ            IN THE NAME OF GOD            บ  '
      print*,'     บ             M.S.Abrishamian              บ  '
      print*,'     บ   K.N. Toosi University of Technology    บ  '
      print*,'     บ               Tehran - Iran              บ  '
      print*,'     บ             P.O.Box 16315-1355           บ  '
      print*,'     บ      Email: msabrish@eetd.kntu.ac.ir     บ  '
      print*,'     ศออออออออออออออออออออออออออออออออออออออออออผ  '
	print*,'                                                   '
C--------------------------<< CONSTANTS >>------------------------------
	JC = (0.D0,1.D0)               !  SQRT(-1)
	PI = 4.D0*DATAN(1.D0)          !  PI = 3.1415
	C = 3.D8                       !  SPEED OF LIGHT [m]
	U0 = 1.256640E-6               !  U0 = PERMEABLITY OF FEEE SPACE
	FR = 1.D9                      !  FREQUENCY
	LAMBDA = C/FR                  !  WAVELENGTH
	BETA = 2.D0 * PI / LAMBDA      !  K = WAVE NUMBER
	W = 2*PI*FR					   !  ANGULAR FREQUENCY
C----------------------------------------------------------------------	  
 	A = LAMBDA/2
	B = LAMBDA/4
C----------------------------<< ANTENNA LOCATION >>--------------------
	I0 = 1                  !  CURENT  ONE AMPER
	X0 = A/2 
	Y0 = B/2
C----------------------------------------------------------------------	
	DPH = 1.D0
	CALL ELIPTIC(A,B,DPH,X,Y,NCELL)
	PRINT*, 'NUMBER OF CELLS = ',NCELL
C-----------------------------------------------------------------------
	DO I = 1 , NCELL
	 IF(I.EQ.1)THEN
	  A1 = X(1)
	  B1 = X(NCELL)
	 ELSEIF(I.EQ.NCELL)THEN
	  A1 = X(NCELL)
	  B1 = X(1)
	 ELSE
	  A1 = X(I)
	  B1 = X(I+1)
	 ENDIF
	 CALL QGAUS(A1,B1,DC)
	 DL(I) = ABS(DC)
	ENDDO
C-----------------------------------------------------------------------
	DO M = 1 , NCELL
	 RMN = BETA*DSQRT( (X(M)-X0)**2 + (Y(M)-Y0)**2 )	 
	 G(M,NCELL+1) = -I0*W*U0*CYBESRH0(RMN)/4
	 DO N = 1 , NCELL
	  IF(M.EQ.N)THEN
	   RES = W*U0*DL(N)/4.0
	   G(M,N) = RES*(1.-JC*2*DLOG(0.163798*BETA*DL(N))/PI )
	  ELSE
	   RMN = BETA*DSQRT((X(M)-X(N))**2 + (Y(M)-Y(N))**2 )
	   G(M,N) = W*U0*DL(N)*CYBESRH0(RMN)/4.
	  ENDIF
	 ENDDO
	ENDDO
C-----------------------------------------------------------------------
	PRINT*,' MATRIX COMPUTATION IS IN PROGRESS '
	CALL GAUSSC(MAX,MAX,MAX+1,NCELL,NCELL+1,G,CJS)
	PRINT*,' MATRIX COMPUTATION IS COMPLETED '
C-----------------------------------------------------------------------
	OPEN(1,FILE='sx.p')
	OPEN(2,FILE='sy.p')
	
	DO ID = 1 , 2			   ! AXIS INDEX
	 IF(ID.EQ.1)I = 1000*A	   ! ALONG X AXIS
	 IF(ID.EQ.2)I = 1000*B	   ! ALONG Y AXIS
	 DO IU = -I , I	  , 4
	  IF(ID.EQ.1)THEN
	   X1 = IU*0.001D0
	   Y1 = 0.0D0
	   R = X1
	  ELSE
	   Y1 = IU*0.001D0
	   X1 = 0.0D0
	   R = Y1
	  ENDIF
	  EZ1 = (0.0D0, 0.0D0)	
	  DO I = 1 , NCELL
	   RMN = BETA*DSQRT( (X(I)-X0)**2 + (Y(I)-Y0)**2 )
	   EZ1 = EZ1 - W*U0*DL(I)*CYBESRH0(RMN)*CJS(I)/4.
	  ENDDO
	  RMN = BETA*DSQRT( (X1-X0)**2 + (Y1-Y0)**2 )
	  EZ2 = 0.0 ! -I0*W*U0*CYBESRH0(RMN)/4.0

	  IF(ID.EQ.1)THEN
	   WRITE(1,31) 100*R, ABS(EZ1+EZ2)
	   WRITE(*,31) 100*R, ABS(EZ1+EZ2)
	  ELSE
	   WRITE(2,31) 100*R, ABS(EZ1+EZ2)
	   WRITE(*,31) 100*R, ABS(EZ1+EZ2)
	  ENDIF
	 ENDDO
	 WRITE(*,*)
	ENDDO
C
 31   FORMAT(3X,F10.4, 5X,F10.5)
	STOP
	END
C***********************************************************************
	COMPLEX*16 FUNCTION CYBESRH0(X)
	IMPLICIT  NONE
	REAL*8 X,T,Y,SIG,BN,BK,BKP1,BKP2,TINY,JN,J1,J0
	REAL*8 Y0,YN,YK,YKM1,YKM2,C(5),PI,GAMMA
	INTEGER M,MM,IU,N,K
	DATA C/17.1032D0, 0.2639D0, 0.6487D0, -0.0018D0, 0.6457D0/
	N = 0
	PI = DACOS(-1.D0)
	IU = DABS(X)
	M = INT( C(1)+C(2)*IU+C(3)*IU+C(4)*IU+C(5)*MAX(N,IU) )
	M = 4*INT(M/4)
	MM = M
	TINY = 3.D-35
	K = MM
	BKP1 = 0.0
	BK = TINY*M
	T = 2.D0*BK
	Y = 2.D0*BK/K
	SIG = 1.D0
	DO K = MM-1,0,-1
	 BKP2 = BKP1
	 BKP1 = BK
	 BK = 2*(K+1)*BKP1/X - BKP2 + TINY*M
	 IF(K.EQ.N) BN = BK
	 IF(K.GT.0.AND.MOD(K,2).EQ.0)THEN
	  T = T + 2*BK
	  SIG = -SIG
	  Y = Y + SIG*2.D0*BK/K
	 ENDIF
	 IF(K.EQ.0)T = T + BK
	ENDDO
	GAMMA = 0.57721566490153286D0
	Y = 2.D0/PI*( DLOG(X/2.) + GAMMA )*BK - 4.D0/PI*Y
	JN = BN/T
	J0 = BK/T
	J1 = BKP1/T
	Y0 = Y/T
	IF(N.GT.0)THEN
	 YKM1 = Y0
	 YK = (J1*Y0 - 2.D0/(PI*X))/J0
	 DO K = 2 , N
	  YKM2 = YKM1
	  YKM1 = YK
	  YK = 2.D0*(K-1)*YKM1/X - YKM2
	 ENDDO
	 YN = YK
	ELSE
	 YN = Y0
	ENDIF
	CYBESRH0 = DCMPLX(JN ,-YN)
	RETURN
	END
C***********************************************************************
	SUBROUTINE ELIPTIC(A,B,DPH,X,Y,L)
	IMPLICIT NONE
	REAL*8 A,B,X(*),Y(*),DPH,PI,PHI,R
	INTEGER N,L,I,J
	PI = DACOS(-1.D0)
	N = 360./DPH
	L = 0
	DO I = 0 , N-1
	 L = L + 1
	 PHI = I*DPH*PI/180.
	 X(L) = A*DCOS(PHI)
	 Y(L) = B*DSIN(PHI)
	ENDDO
	DO I = 1 , L
	 DO J = 1 , L
	  IF(I.NE.J)THEN
	   R = DSQRT( (X(I)-X(J))**2 + (Y(I)-Y(J))**2 )
	   IF(R.EQ.0.0)THEN
	    PRINT*,'SOMETHING WRONG !!!!!!!!!!!'
	    STOP
	   ENDIF
	  ENDIF
	 ENDDO
	ENDDO
	PRINT*,'THERE IS NO MISTAKE ????'
	RETURN
	END
C***********************************************************************
	REAL*8 FUNCTION FUN(X)
	IMPLICIT NONE
	COMMON/AB/A,B
	REAL*8 X,A,B
	 FUN = SQRT(1.-B*B/A/A+B*B/(A*A-X*X))
	RETURN
	END
c***********************************************************************
	SUBROUTINE QGAUS(A,B,S)
	IMPLICIT NONE
	INTEGER J
	REAL*8 S,FUN,X(5),W(5),XM,XR,DX,A,B
	EXTERNAL FUN
	DATA X/.1488743389,.4333953941,.6794095682,
     *    .8650633666,.9739065285/
	DATA W/.2955242247,.2692667193,.2190863625,
     *    .1494513491,.0666713443/
	XM = 0.5*(B+A)
	XR = 0.5*(B-A)
	S = 0.0
	DO J = 1 , 5
	  DX = XR*X(J)
	  S = S+W(J)*(FUN(XM+DX)+FUN(XM-DX))
	ENDDO
	S=XR*S
	RETURN
	END
C***********************************************************************
	SUBROUTINE GAUSSC(IR,IC,IC1,N,M,A,X)
	IMPLICIT NONE
	INTEGER IR,IC,IC1,L,M,N,KP1,IP1,J,K,I,JU,NV
	COMPLEX*16 TV,TU,SUM,A(IR,IC1),X(IC)
	REAL*8 BIG,AB
	L = N-1
	DO K = 1 , L
	 JU = K
	 BIG = CDABS(A(K,K))
	 KP1 = K + 1
	 DO I = KP1 , N
	  AB = CDABS(A(I,K))
	  IF(ABS(BIG-AB).LT.0.D0)THEN
	   BIG = AB
	   JU = I
	  ENDIF
	 ENDDO
	 IF(JU-K.EQ.0)THEN
	  DO I = KP1 , N
	   TU = A(I,K)/A(K,K)
	   DO J = KP1 , M
	    A(I,J)= A(I,J) - TU*A(K,J)
	   ENDDO
	  ENDDO
	  DO I = KP1 , N
	   A(I,K) = (0.0,0.0)
	  ENDDO
	 ELSE
	  DO J = K , M
	   TV = A(JU,J)
	   A(JU,J) = A(K,J)
	   A(K,J) = TV
	  ENDDO
	 ENDIF
	ENDDO
	X(N) = A(N,M)/A(N,N)
	DO  NV = 1 , L
	 SUM = (0.0,0.0)
	 I = N - NV
	 IP1 = I + 1
	 DO J = IP1 , N
	  SUM = SUM + A(I,J)*X(J)
	 ENDDO
	 X(I) = (A(I,M)-SUM)/A(I,I)
	ENDDO
	RETURN
	END
C***********************************************************************
