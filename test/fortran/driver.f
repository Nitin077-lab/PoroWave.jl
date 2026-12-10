C Driver: reads 8 node coordinates and 10 props from stdin, writes BKK, BCC, BMM (32x32).
      PROGRAM DRV
      IMPLICIT REAL*8(A-H,O-Z)
      DIMENSION RHS(32,1),AMATRX(32,32),SVARS(200),ENERGY(8),PROPS(10),
     1 COORDS(2,8),U(32),DU(32,1),V(32),A(32),TIME(2),PARAMS(3),
     2 JDLTYP(1,1),ADLMAG(1,1),DDLMAG(1,1),PREDEF(2,1,8),LFLAGS(5),JPROPS(1)
      READ(*,*) ((COORDS(J,I),J=1,2),I=1,8)
      READ(*,*) (PROPS(I),I=1,10)
      DO I=1,32
        U(I)=0.D0
        V(I)=0.D0
        A(I)=0.D0
        DU(I,1)=0.D0
      ENDDO
      DO I=1,200
        SVARS(I)=0.D0
      ENDDO
      TIME(1)=1.D0
      TIME(2)=1.D0
      DO K=2,4
        LFLAGS(1)=11
        LFLAGS(2)=0
        LFLAGS(3)=K
        LFLAGS(4)=0
        LFLAGS(5)=0
        CALL UWBASE(RHS,AMATRX,SVARS,ENERGY,32,1,200,PROPS,10,COORDS,
     1   2,8,U,DU,V,A,1,TIME,1.D-2,1,1,1,PARAMS,0,JDLTYP,ADLMAG,
     2   PREDEF,1,LFLAGS,32,DDLMAG,1,PNEWDT,JPROPS,1,1.D0)
        DO I=1,32
          WRITE(*,'(32ES25.16)') (AMATRX(I,J),J=1,32)
        ENDDO
      ENDDO
      END
      SUBROUTINE XIT
      STOP 'XIT'
      END
