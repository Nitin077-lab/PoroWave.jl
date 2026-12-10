C Extracted verbatim from the authors' Abaqus user element (UW, frozen version), subroutine UWBASE
      SUBROUTINE UWBASE(RHS,AMATRX,SVARS,ENERGY,NDOFEL,NRHS,NSVARS,
     1     PROPS,NPROPS,COORDS,MCRD,NNODE,U,DU,V,A,JTYPE,TIME,DTIME,
     2     KSTEP,KINC,JELEM,PARAMS,NDLOAD,JDLTYP,ADLMAG,PREDEF,
     3     NPREDF,LFLAGS,MLVARX,DDLMAG,MDLOAD,PNEWDT,JPROPS,NJPROP,
     4     PERIOD)
C  
      INCLUDE 'ABA_PARAM.INC'
C
      DIMENSION RHS(MLVARX,*),AMATRX(NDOFEL,NDOFEL),PROPS(*),
     1     SVARS(*),ENERGY(8),COORDS(MCRD,NNODE),U(NDOFEL),
     2     DU(MLVARX,*),V(NDOFEL),A(NDOFEL),TIME(2),PARAMS(*),
     3     JDLTYP(MDLOAD,*),ADLMAG(MDLOAD,*),DDLMAG(MDLOAD,*),
     4     PREDEF(2,NPREDF,NNODE),LFLAGS(*),JPROPS(*)     
C   
      PARAMETER (HALF=0.5D0,ZERO=0.D0,ONE=1.D0,TWO=2.D0,THREE=3.D0)
      DIMENSION SRESID(NDOFEL),
     1      BMM(NDOFEL,NDOFEL),BCC(NDOFEL,NDOFEL),BKK(NDOFEL,NDOFEL),
     2      BM2(NDOFEL,NDOFEL),SSTRAIN(3),SSTRESS(3),SSTRESS2(3),
     3      BKWW(16,16),BKUW(16,16),BBUTM(16),BKUU(16,16),BKRR(16,16),
     4      BBUTDMMT(16,3), BBUTD(16,3),
     4      BXM(3),BBW(16),BBU(3,16),
     5      BCWW(16,16),BCRR(16,16),BMWW(16,16),BMUW(16,16),BMUU(16,16),BMRR(16,16),
     6      BNU(2,16),BSHAP(8),BNXY(2,8),BJI(2,2),
     7      BJ(2,2),BN(2,8),D(3,3),BDMMT(3,3),GAUSS(9,2),GWEIGHT(9)      
C 
C BEGIN ISOLATED OUTPUT DECLARATIONS
      DIMENSION E5OLDV(NDOFEL)
C END ISOLATED OUTPUT DECLARATIONS
      APS=PROPS(1)
      APF=PROPS(2)
      AN=PROPS(3)
      ALAME2=PROPS(4)
      AV=PROPS(5)
      AK=PROPS(6)
      AA=PROPS(7)
      AQ=PROPS(8)
      AT=PROPS(9)
      ADAMP=PROPS(10)            
C
      APA=0.0D0
C
      ADAMP1=0.0D0
      ADAMP2=0.0D0
C
      AB=AN*AN*APF*9.8D0/AK  
C 
      ALAME1=TWO*ALAME2*AV/(ONE-TWO*AV)
C          
      D(1,1)=ALAME1+TWO*ALAME2
      D(2,2)=ALAME1+TWO*ALAME2
      D(1,2)=ALAME1
      D(2,1)=ALAME1
      D(1,3)=ZERO
      D(2,3)=ZERO
      D(3,1)=ZERO
      D(3,2)=ZERO
      D(3,3)=ALAME2  
C      
      BDMMT(1,1)=D(1,1)+(AA-AN)*(AA-AN)*AQ
      BDMMT(2,2)=D(2,2)+(AA-AN)*(AA-AN)*AQ
      BDMMT(1,2)=D(1,2)+(AA-AN)*(AA-AN)*AQ
      BDMMT(2,1)=D(2,1)+(AA-AN)*(AA-AN)*AQ
      BDMMT(1,3)=D(1,3)
      BDMMT(2,3)=D(2,3)
      BDMMT(3,1)=D(3,1)
      BDMMT(3,2)=D(3,2)
      BDMMT(3,3)=D(3,3)        
C
      DO K1=1,NDOFEL 
          SRESID(K1)=ZERO        
          DO KRHS=1,NRHS
             RHS(K1,KRHS)=ZERO
          ENDDO
          DO K2=1,NDOFEL
             BM2(K2,K1)=ZERO
             BCC(K2,K1)=ZERO
             BKK(K2,K1)=ZERO
             BMM(K2,K1)=ZERO             
             AMATRX(K2,K1)=ZERO
          ENDDO
      ENDDO
C     
      DO I=1,16
         DO J=1,16
            BMUU(I,J)=ZERO
            BMUW(I,J)=ZERO
            BMWW(I,J)=ZERO
            BMRR(I,J)=ZERO
            BCWW(I,J)=ZERO
            BKUU(I,J)=ZERO
            BKRR(I,J)=ZERO
            BKUW(I,J)=ZERO
            BKWW(I,J)=ZERO
            BCRR(I,J)=ZERO
         ENDDO
      ENDDO                       
C     
      QG=SQRT(0.6D0)
      KG=0
      DO IG=1,3
        DO JG=1,3
          KG=KG+1
          GAUSS(KG,1)=(IG-2)*QG
          GAUSS(KG,2)=(JG-2)*QG
          WX=5.D0/9.D0
          WY=5.D0/9.D0
          IF (IG.EQ.2) WX=8.D0/9.D0
          IF (JG.EQ.2) WY=8.D0/9.D0
          GWEIGHT(KG)=WX*WY
        ENDDO
      ENDDO
      DO Kintk=1,9
           xi=GAUSS(Kintk,1)
           eta=GAUSS(Kintk,2)
           DO I=1,2
             DO J=1,NNODE
               BN(I,J)=ZERO
             ENDDO
           ENDDO
C                 
           CALL RWQ8(xi,eta,BSHAP,BN)
C
           DO I=1,2
             DO J=1,2
                BJ(I,J)=ZERO
             ENDDO
           ENDDO
C         
           DO J=1,NNODE
             BJ(1,1)=BJ(1,1)+BN(1,J)*COORDS(1,J)
             BJ(1,2)=BJ(1,2)+BN(1,J)*COORDS(2,J)
             BJ(2,1)=BJ(2,1)+BN(2,J)*COORDS(1,J)
             BJ(2,2)=BJ(2,2)+BN(2,J)*COORDS(2,J)
           ENDDO
C
           BDETJ=ZERO           
           BDETJ=BJ(2,2)*BJ(1,1)-BJ(1,2)*BJ(2,1)
           BWGT=BDETJ*GWEIGHT(Kintk)*AT
C	
           DO I=1,2
              DO J=1,2
                   BJI(I,J)=ZERO
              ENDDO
           ENDDO           
C
           BJI(1,1)=BJ(2,2)/BDETJ
           BJI(1,2)=-1*BJ(1,2)/BDETJ
           BJI(2,1)=-1*BJ(2,1)/BDETJ
           BJI(2,2)=BJ(1,1)/BDETJ
C           
           DO I=1,2
             DO J=1,NNODE
               BNXY(I,J)=ZERO
             ENDDO
           ENDDO
C            
           DO I=1,2
             DO J=1,NNODE
               DO K=1,2
                  BNXY(I,J)=BNXY(I,J)+BJI(I,K)*BN(K,J)
               ENDDO
             ENDDO
           ENDDO    
C 
           DO I=1,2
             DO J=1,16
                BNU(I,J)=ZERO
             ENDDO
           ENDDO
C          
           NGAH=0
           DO J=1,NNODE
              MGAH=NGAH+1
              NGAH=MGAH+1              
              BNU(1,MGAH)=BSHAP(J)
              BNU(1,NGAH)=0.D0
              BNU(2,MGAH)=0.D0
              BNU(2,NGAH)=BSHAP(J)
           ENDDO            
C           
           DO I=1,16
             DO J=1,16
               DO K=1,2
                 BMUU(I,J)=BMUU(I,J)+
     *                  BNU(K,I)*BNU(K,J)*((1.0D0-AN)*APS+APA)*BWGT
                 BMUW(I,J)=BMUW(I,J)+BNU(K,I)*BNU(K,J)*(-APA)*BWGT
                 BMWW(I,J)=BMWW(I,J)+
     *                  BNU(K,I)*BNU(K,J)*(AN*APF+APA)*BWGT
                 BMRR(I,J)=BMRR(I,J)+
     *                  BNU(K,I)*BNU(K,J)*(1.0D0-AN)*APS*BWGT
                 BCWW(I,J)=BCWW(I,J)+BNU(K,I)*BNU(K,J)*AB*BWGT
               ENDDO
             ENDDO
           ENDDO          
C
           DO I=1,16
              BBW(I)=ZERO
              DO J=1,3
                BBU(J,I)=ZERO
              ENDDO
           ENDDO
C               
           DO K=1,NNODE
             BBU(1,K*2-1)=BNXY(1,K)
             BBU(2,K*2)=BNXY(2,K)
             BBU(3,K*2-1)=BNXY(2,K)
             BBU(3,K*2)=BNXY(1,K)
             BBW(K*2-1)=BNXY(1,K)
             BBW(K*2)=BNXY(2,K)
           ENDDO
C
           DO I=1,3
               BXM(I)=ZERO
           ENDDO
C                          
           BXM(1)=1.D0
           BXM(2)=1.D0
           BXM(3)=0.D0                                 
C
           DO I=1,16
              DO J=1,3
                 BBUTDMMT(I,J)=ZERO
                 BBUTD(I,J)=ZERO
              ENDDO
           ENDDO
C
           DO I=1,16
              DO J=1,3
                 DO K=1,3 
                    BBUTDMMT(I,J)=BBUTDMMT(I,J)+BBU(K,I)*BDMMT(K,J)
                    BBUTD(I,J)=BBUTD(I,J)+BBU(K,I)*D(K,J)
                 ENDDO
              ENDDO
           ENDDO                                  
C           
           DO I=1,16
             DO J=1,16
               DO K=1,3
                 BKUU(I,J)=BKUU(I,J)+BBUTDMMT(I,K)*BBU(K,J)*BWGT
                 BKRR(I,J)=BKRR(I,J)+BBUTD(I,K)*BBU(K,J)*BWGT
               ENDDO
             ENDDO
           ENDDO
C                      
           DO I=1,16
              BBUTM(I)=ZERO
           ENDDO
C                      
           DO I=1,16
              DO K=1,3
                 BBUTM(I)=BBUTM(I)+BBU(K,I)*BXM(K)
              ENDDO
           ENDDO
C
           DO I=1,16
             DO J=1,16
              BKUW(I,J)=BKUW(I,J)+BBUTM(I)*BBW(J)*AN*(AA-AN)*AQ*BWGT
              BKWW(I,J)=BKWW(I,J)+BBW(I)*BBW(J)*AN*AN*AQ*BWGT
             ENDDO
           ENDDO                 	
C
           DO I=1,3
              SSTRAIN(I)=ZERO
              SSTRESS(I)=ZERO
              SSTRESS2(I)=ZERO
           ENDDO
C
           BBWW=ZERO
           BPF=ZERO
C                              
           DO I=1,3
              DO K=1,16
              	SSTRAIN(I)=SSTRAIN(I)+BBU(I,K)*U(K)
              ENDDO
           ENDDO
C           
           DO I=1,3
              DO K=1,3
              	SSTRESS(I)=SSTRESS(I)+D(I,K)*SSTRAIN(K)
              ENDDO
           ENDDO
C
           DO K=1,16
              BBWW=BBWW+AN*BBW(K)*(U(K+16)-U(K))
           ENDDO
C
           BPF=AA*AQ*(SSTRAIN(1)+SSTRAIN(2))+AQ*BBWW
C
           SSTRESS2(1)=SSTRESS(1)+AA*BPF
           SSTRESS2(2)=SSTRESS(2)+AA*BPF
           SSTRESS2(3)=SSTRESS(3)
C                                                                
           DO I=1,3
              SVARS(I+(Kintk-1)*4)=SSTRESS2(I)
           ENDDO
           SVARS(4*Kintk)=BPF
C     
      ENDDO
C
      DO I=1,16
        DO J=1,16
           BCRR(I,J)=ADAMP1*BMRR(I,J)+ADAMP2*BKRR(I,J)          
        ENDDO
      ENDDO
C
      DO I=1,16
        DO J=1,16
           BMM(I,J)=BMUU(I,J)
           BMM(I,J+16)=BMUW(I,J)
           BMM(I+16,J)=BMUW(J,I)
           BMM(I+16,J+16)=BMWW(I,J)
           BCC(I,J)=BCWW(I,J)+BCRR(I,J)
           BCC(I,J+16)=-BCWW(I,J)
           BCC(I+16,J)=-BCWW(J,I)
           BCC(I+16,J+16)=BCWW(I,J)
           BKK(I,J)=BKUU(I,J)
           BKK(I,J+16)=BKUW(I,J)
           BKK(I+16,J)=BKUW(J,I)
           BKK(I+16,J+16)=BKWW(I,J)           
        ENDDO
      ENDDO
C      
C Core v3: provide initial mass/acceleration and matrix-only requests.
C Physical instantaneous energies 1/2; viscous work remains external audit.
      ENERGY(1)=0.D0
      ENERGY(2)=0.D0
      DO I=1,NDOFEL
        DO J=1,NDOFEL
          ENERGY(1)=ENERGY(1)+0.5D0*V(I)*BMM(I,J)*V(J)
          ENERGY(2)=ENERGY(2)+0.5D0*U(I)*BKK(I,J)*U(J)
        ENDDO
      ENDDO
C BEGIN ISOLATED OUTPUT BOOKKEEPING
C ENERGY5 is diagnostic trapezoidal integral of instantaneous viscous
C rate, not discrete HHT force work or a continuous-time exact integral.
      IF (NSVARS.LT.166) THEN
        WRITE(7,*) 'ENERGY5 OBSERVER NEEDS 166 STATES'
        CALL XIT
      ENDIF
      E5OLD=ENERGY(5)
      DO I=1,32
        E5OLDV(I)=SVARS(100+I)
      ENDDO
      RATE0=0.D0
      RATE1=0.D0
      DO I=1,16
        DO J=1,16
          RATE0=RATE0+(E5OLDV(I+16)-E5OLDV(I))*BCWW(I,J)
     *               *(E5OLDV(J+16)-E5OLDV(J))
     *               +E5OLDV(I)*BCRR(I,J)*E5OLDV(J)
          RATE1=RATE1+(V(I+16)-V(I))*BCWW(I,J)
     *               *(V(J+16)-V(J))+V(I)*BCRR(I,J)*V(J)
        ENDDO
      ENDDO
      ENERGY(5)=E5OLD
      IF (LFLAGS(3).EQ.6 .AND. TIME(1).LE.0.D0) THEN
        ENERGY(5)=0.D0
        DO I=1,32
          SVARS(100+I)=V(I)
        ENDDO
      ENDIF
      IF (LFLAGS(3).EQ.1 .AND. KINC.GT.0
     *    .AND. TIME(1).GT.0.D0) THEN
        ENERGY(5)=E5OLD+0.5D0*DTIME*(RATE0+RATE1)
        DO I=1,32
          SVARS(100+I)=V(I)
        ENDDO
      ENDIF
C END ISOLATED OUTPUT BOOKKEEPING
      IF (LFLAGS(3).EQ.4 .OR. LFLAGS(3).EQ.6) THEN
        DO I=1,NDOFEL
          IF (LFLAGS(3).EQ.6) SVARS(36+I)=0.D0
          DO J=1,NDOFEL
            AMATRX(I,J)=BMM(I,J)
            IF (LFLAGS(3).EQ.6) THEN
              RHS(I,1)=RHS(I,1)-BKK(I,J)*U(J)-BCC(I,J)*V(J)
              SVARS(36+I)=SVARS(36+I)+BKK(I,J)*U(J)
     *                                      +BCC(I,J)*V(J)
            ENDIF
          ENDDO
        ENDDO
        RETURN
      ENDIF
      IF (LFLAGS(3).EQ.2 .OR. LFLAGS(3).EQ.3) THEN
        DO I=1,NDOFEL
          DO J=1,NDOFEL
            IF (LFLAGS(3).EQ.2) AMATRX(I,J)=BKK(I,J)
            IF (LFLAGS(3).EQ.3) AMATRX(I,J)=BCC(I,J)
          ENDDO
        ENDDO
        RETURN
      ENDIF
      IF (LFLAGS(3).EQ.100) RETURN
      IF (LFLAGS(3).NE.1) THEN
        WRITE(7,*) 'UW CORE V3 UNSUPPORTED CALL FLAG',LFLAGS(3)
        CALL XIT
      ENDIF
      IF (LFLAGS(3).EQ.1) THEN
        IF (LFLAGS(1).EQ.11 .OR. LFLAGS(1).EQ.12) THEN 
          ALPHA = PARAMS(1)
          BETA  = PARAMS(2)
          GAMMA = PARAMS(3)
C                   
          DADU = ONE/(BETA*DTIME**2)
          DVDU = GAMMA/(BETA*DTIME)
C
          DO K1=1,NDOFEL
            DO K2=1,NDOFEL
               AMATRX(K1,K2)=BMM(K1,K2)*DADU
               RHS(K1,1)=RHS(K1,1)-BMM(K1,K2)*A(K2)
            ENDDO
          ENDDO
C
          DO K1=1,NDOFEL
              DO K2=1,NDOFEL
                 AMATRX(K1,K2)=AMATRX(K1,K2)+DVDU*(ONE+ALPHA)*BCC(K1,K2)
     *                         +(ONE+ALPHA)*BKK(K1,K2)
              ENDDO
          ENDDO
C 
          DO K1=1,NDOFEL
             DO K2=1,NDOFEL
               SRESID(K1)=SRESID(K1)+BCC(K1,K2)*V(K2)+BKK(K1,K2)*U(K2)
             ENDDO 
          ENDDO
C
          DO K1=1,NDOFEL
             RHS(K1,1)=RHS(K1,1)-
     *                ((ONE+ALPHA)*SRESID(K1)-ALPHA*SVARS(K1+36))
          ENDDO
C         
          DO K1=1,NDOFEL
           SVARS(K1+36)=SRESID(K1)
          ENDDO
C          
         ENDIF
       ENDIF

C                                                                     
      RETURN
      END   
      SUBROUTINE RWQ8(X,Y,N,DN)
      INCLUDE 'ABA_PARAM.INC'
      DOUBLE PRECISION N
      DIMENSION N(8),DN(2,8),SXARR(4),SYARR(4)
      DATA SXARR /-1.D0,1.D0,1.D0,-1.D0/
      DATA SYARR /-1.D0,-1.D0,1.D0,1.D0/
      DO I=1,4
        SX=SXARR(I)
        SY=SYARR(I)
        N(I)=0.25D0*(1.D0+SX*X)*(1.D0+SY*Y)
     *                    *(SX*X+SY*Y-1.D0)
        DN(1,I)=0.25D0*SX*(1.D0+SY*Y)*(2.D0*SX*X+SY*Y)
        DN(2,I)=0.25D0*SY*(1.D0+SX*X)*(SX*X+2.D0*SY*Y)
      ENDDO
      N(5)=0.5D0*(1.D0-X*X)*(1.D0-Y)
      N(6)=0.5D0*(1.D0+X)*(1.D0-Y*Y)
      N(7)=0.5D0*(1.D0-X*X)*(1.D0+Y)
      N(8)=0.5D0*(1.D0-X)*(1.D0-Y*Y)
      DN(1,5)=-X*(1.D0-Y)
      DN(2,5)=-0.5D0*(1.D0-X*X)
      DN(1,6)=0.5D0*(1.D0-Y*Y)
      DN(2,6)=-(1.D0+X)*Y
      DN(1,7)=-X*(1.D0+Y)
      DN(2,7)=0.5D0*(1.D0-X*X)
      DN(1,8)=-0.5D0*(1.D0-Y*Y)
      DN(2,8)=-(1.D0-X)*Y
      RETURN
      END
