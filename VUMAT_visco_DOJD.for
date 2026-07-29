!----------------------------------------------------------------------
!    VUMAT FOR FINITE VISCOELASTIC THEORY (NO DAMAGE) — FIXED VERSION
!    Converted from UMAT_visco_FGJD.for (Reese & Govindjee, 1998)
!    VUMAT conversion: damage removed, vectorized over NBLOCK
!    Works for n viscoelastic branches and any strain energy density 
!    depending on I1, I2, J
!    Authors: Damien Ollion, Julie Diani
!
!
!    PROPS layout (Lambert-Diani-Rey) :
!      PROPS(1)  - TEMPREF
!      PROPS(2)  - CWLF1
!      PROPS(3)  - CWLF2
!      PROPS(4)  - A0EQ  (equilibre, module = exp(a0))
!      PROPS(5)  - A1EQ
!      PROPS(6)  - A2EQ
!      PROPS(7)  - B0EQ  
!      PROPS(8)  - B1EQ  
!      PROPS(9)  - KELAS (equilibrium bulk modulus)
!      PROPS(10) - A0NEQ (branche 1)
!      PROPS(11) - A1NEQ
!      PROPS(12) - A2NEQ
!      PROPS(13) - B0NEQ 
!      PROPS(14) - B1NEQ 
!      PROPS(15) - KVIS  (branch 1 bulk modulus)
!      PROPS(16) - ETADEV (branch 1 deviatoric viscosity)
!      PROPS(17) - ETAVOL (branch 1 volumetric viscosity)
!      (repeat PROPS(10..17) pattern for additional branches, 8 par branche)
!      => NPROPS = 9 + 8*N_BRANCHES
!
!    STATEV layout (damage removed — only 6 per branch):
!      STATEV(6 + 4*(N_B-1)) = Be(1,1)  branch N_B
!      STATEV(7 + 4*(N_B-1)) = Be(2,2)
!      STATEV(8 + 4*(N_B-1)) = Be(3,3)
!      STATEV(9 + 4*(N_B-1)) = Be(1,2)
!      STATEV(10 + 4*(N_B-1)) = Be(1,3)
!      STATEV(11 + 4*(N_B-1)) = Be(2,3)
!    => NSTATV = 6 * N_BRANCHES  (set *Depvar accordingly)
!       e.g. 1 branch => *Depvar = 6
!            2 branches => *Depvar = 12
!
!    Run with:
!      abaqus job=myJob input=myJob.inp user=VUMAT_visco_FGJD.for
!             explicit interactive
!
!    This program is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU General Public License for more details.
!
!    You should have received a copy of the GNU General Public License
!    along with this program.  If not, see https://www.gnu.org/licenses/
! ---------------------------------------------------------------------
!----------------------------------------------------------------------
      SUBROUTINE VUMAT(
!     Read only
     1  NBLOCK, NDIR, NSHR, NSTATEV, NFIELDV, NPROPS, LANNEAL,
     2  STEPTIME, TOTALTIME, DT, CMNAME, COORDMP, CHARLEN,
     3  PROPS, DENSITY, STRAININC, RELSPININC,
     4  TEMPOLD, STRETCHOLD, DEFGRADOLD, FIELDOLD,
     5  STRESSOLD, STATEOLD, ENERINTERNOLD, ENERINELASOLD,
     6  TEMPNEW, STRETCHNEW, DEFGRADNEW, FIELDNEW,
!     Write only
     7  STRESSNEW, STATENEW, ENERINTERNNEW, ENERINELASNEW)
!
      INCLUDE 'VABA_PARAM.INC'
!
      CHARACTER*80 CMNAME
!
!     --- Read-only arrays ---
      DIMENSION PROPS(NPROPS), DENSITY(NBLOCK),
     1  COORDMP(NBLOCK,3), CHARLEN(NBLOCK),
     2  STRAININC(NBLOCK,NDIR+NSHR),
     3  RELSPININC(NBLOCK,NSHR),
     4  TEMPOLD(NBLOCK), TEMPNEW(NBLOCK),
     5  STRETCHOLD(NBLOCK,NDIR+NSHR),
     6  STRETCHNEW(NBLOCK,NDIR+NSHR),
     7  DEFGRADOLD(NBLOCK,NDIR+NSHR+NSHR),
     8  DEFGRADNEW(NBLOCK,NDIR+NSHR+NSHR),
     9  FIELDOLD(NBLOCK,NFIELDV), FIELDNEW(NBLOCK,NFIELDV),
     1  STRESSOLD(NBLOCK,NDIR+NSHR),
     2  STATEOLD(NBLOCK,NSTATEV),
     3  ENERINTERNOLD(NBLOCK), ENERINELASOLD(NBLOCK)
!
!     --- Write-only arrays ---
      DIMENSION STRESSNEW(NBLOCK,NDIR+NSHR),
     1  STATENEW(NBLOCK,NSTATEV),
     2  ENERINTERNNEW(NBLOCK), ENERINELASNEW(NBLOCK)
!
! ---------------------------------------------------------------------
!     LOCAL ARRAYS — automatic arrays sized from NSTATEV (dummy argument)
!     NSTATEV/6 is a legal adjustable bound in Fortran 90/95 because
!     NSTATEV is known at subroutine entry.
! ---------------------------------------------------------------------
!
      DOUBLE PRECISION BeOLD(NSTATEV/6,3,3)
      DOUBLE PRECISION BeOLDINV(NSTATEV/6,3,3)
      DOUBLE PRECISION CiOLD(NSTATEV/6,3,3)
      DOUBLE PRECISION CiOLDINV(NSTATEV/6,3,3)
      DOUBLE PRECISION BeTR(NSTATEV/6,3,3)
      DOUBLE PRECISION BeTR_(NSTATEV/6,3,3)
      DOUBLE PRECISION PVBeTR(NSTATEV/6,3)
      DOUBLE PRECISION PDBeTR(NSTATEV/6,3,3)
      DOUBLE PRECISION EPSeTR(NSTATEV/6,3)
      DOUBLE PRECISION EPSe(NSTATEV/6,3)
      DOUBLE PRECISION DELEPSe(NSTATEV/6,3)
      DOUBLE PRECISION Be(NSTATEV/6,3,3)
      DOUBLE PRECISION PVBe(NSTATEV/6,3)
      DOUBLE PRECISION PVBeBAR(NSTATEV/6,3)
      DOUBLE PRECISION RESVEC(NSTATEV/6,3)
      DOUBLE PRECISION KMAT(NSTATEV/6,3,3)
      DOUBLE PRECISION KINV(NSTATEV/6,3,3)
      DOUBLE PRECISION TAUNEQ(NSTATEV/6,3,3)
      DOUBLE PRECISION TAUNEQD(NSTATEV/6,3,3)
      DOUBLE PRECISION TAUNEQH(NSTATEV/6,3,3)
      DOUBLE PRECISION PVTAUNEQ(NSTATEV/6,3)
      DOUBLE PRECISION PVTAUNEQD(NSTATEV/6,3)
      DOUBLE PRECISION PVTAUNEQH(NSTATEV/6)
      DOUBLE PRECISION PDTAUNEQ(NSTATEV/6,3,3)
      DOUBLE PRECISION SIGMANEQ(NSTATEV/6,3,3)
      DOUBLE PRECISION DPVDEVTAUDEPSe(NSTATEV/6,3,3)
      DOUBLE PRECISION DPVHYDTAUDEPSe(NSTATEV/6)
      DOUBLE PRECISION ALPHANEQ(NSTATEV/6)
      DOUBLE PRECISION ALPHANEQ0(NSTATEV/6)
      DOUBLE PRECISION DALPHANEQDI1(NSTATEV/6)
      DOUBLE PRECISION DALPHANEQDI2(NSTATEV/6)
      DOUBLE PRECISION DBETANEQDI1(NSTATEV/6)
      DOUBLE PRECISION DBETANEQDI2(NSTATEV/6)
      DOUBLE PRECISION DI1eDEPSe(NSTATEV/6,3)
      DOUBLE PRECISION DI2eDEPSe(NSTATEV/6,3)
      DOUBLE PRECISION MUVIS(NSTATEV/6)
      DOUBLE PRECISION KVIS(NSTATEV/6)
      DOUBLE PRECISION ETADEV(NSTATEV/6)
      DOUBLE PRECISION ETAVOL(NSTATEV/6)
!     --- LAMBERT-DIANI-REY : parametres lus depuis PROPS (pas hardcodes) ---
      DOUBLE PRECISION A0NEQ(NSTATEV/6), A1NEQ(NSTATEV/6), A2NEQ(NSTATEV/6)
      DOUBLE PRECISION B0NEQ(NSTATEV/6), B1NEQ(NSTATEV/6)
      DOUBLE PRECISION BETANEQ(NSTATEV/6)
      DOUBLE PRECISION I1NEQ(NSTATEV/6)
      DOUBLE PRECISION I2NEQ(NSTATEV/6)
      DOUBLE PRECISION Je(NSTATEV/6)
      DOUBLE PRECISION NORMRES(NSTATEV/6)
      LOGICAL          CONVERGED(NSTATEV/6)
!
!     Equilibrium (EQ) arrays
      DOUBLE PRECISION BTOT(3,3)
      DOUBLE PRECISION BTOT_(3,3)
      DOUBLE PRECISION PVBTOT(3)
      DOUBLE PRECISION PDBTOT(3,3)
      DOUBLE PRECISION PVBBAR(3)
      DOUBLE PRECISION PVTAUEQ(3)
      DOUBLE PRECISION PVTAUEQD(3)
      DOUBLE PRECISION PVTAUEQH
      DOUBLE PRECISION SIGMAEQ(3,3)
      DOUBLE PRECISION SIGMAEQD(3,3)
      DOUBLE PRECISION SIGMAEQH(3,3)
      DOUBLE PRECISION STRESSTOT(3,3)
      DOUBLE PRECISION IDT2(3,3)
!
!     Deformation gradient (reconstructed from DEFGRAD arrays)
      DOUBLE PRECISION DFGRD0(3,3)
      DOUBLE PRECISION DFGRD1(3,3)
!     Right stretch tensors in corotational frame (for NEQ branch update)
      DOUBLE PRECISION UOLD(3,3)
      DOUBLE PRECISION UNEW(3,3)
!
!     Scalar variables
      DOUBLE PRECISION MU, KELAS
      DOUBLE PRECISION A0EQ, A1EQ, A2EQ, B0EQ, B1EQ, BETAEQ, I1EQ, I2EQ
      DOUBLE PRECISION DET
      DOUBLE PRECISION TEMPREF, CWLF1, CWLF2, TCUR, LOGaT
      DOUBLE PRECISION ALPHAEQ
      DOUBLE PRECISION ALPHAEQ0, DBETAEQDI2
!
!     Counters and flags
      INTEGER KM, N_B, N_BRANCHES, ITER, I, J, K, N
      LOGICAL OK_FLAG
      DOUBLE PRECISION :: RESTOL  = 1.0D-9
      DOUBLE PRECISION :: DETMIN  = 1.0D-6
      DOUBLE PRECISION :: LOGATMAX = 10.0D0
      DOUBLE PRECISION :: STEPCAP = 0.5D0
      DOUBLE PRECISION :: STAGTOL = 0.9D0
      INTEGER          :: STAGWINDOW = 10
      INTEGER          :: STAGCHECKSTART = 20
      DOUBLE PRECISION JeM23, INVDEV, INVVOL, STEPNORM, CHECKRES
!
      PARAMETER(ZERO=0.D0, ONE=1.D0, TWO=2.D0, THREE=3.D0, FOUR=4.D0,
     1 EIGHT=8.D0, NINE=9.D0, TEN=10.D0)
!
! ---------------------------------------------------------------------
!     STEP 00 - MATERIAL CONSTANTS AND WLF SHIFT 
! ---------------------------------------------------------------------
! number of viscoelastic branches
	N_BRANCHES = NSTATEV/6

	TEMPREF = PROPS(1)
        CWLF1   = PROPS(2)
        CWLF2   = PROPS(3)
!       IDENTITY TENSOR
      IDT2 = ZERO
      DO I = 1,3
          IDT2(I,I) = ONE
      END DO
! =====================================================================
!     MAIN LOOP OVER MATERIAL POINTS
! =====================================================================
      DO KM = 1, NBLOCK
       TCUR=0.5*(TEMPOLD(KM)+TEMPNEW(KM))
       LOGaT   = (CWLF1*(TEMPREF - TCUR)) /
     1           (CWLF2 + (TCUR - TEMPREF))
!
      LOGaT = MAX(-LOGATMAX, MIN(LOGATMAX, LOGaT))
!     
      A0EQ  = PROPS(4)
      A1EQ  = PROPS(5)
      A2EQ  = PROPS(6)
      B0EQ  = PROPS(7)
      B1EQ  = PROPS(8)
      KELAS = PROPS(9)
!
      DO N_B = 1, N_BRANCHES
         A0NEQ(N_B)  = PROPS(10 + 8*(N_B-1))
         A1NEQ(N_B)  = PROPS(11 + 8*(N_B-1))
         A2NEQ(N_B)  = PROPS(12 + 8*(N_B-1))
         B0NEQ(N_B)  = PROPS(13 + 8*(N_B-1))
         B1NEQ(N_B)  = PROPS(14 + 8*(N_B-1))
         KVIS(N_B)   = PROPS(15 + 8*(N_B-1))
         ETADEV(N_B) = PROPS(16 + 8*(N_B-1)) * (TEN**LOGaT)
         ETAVOL(N_B) = PROPS(17 + 8*(N_B-1)) * (TEN**LOGaT)
      END DO
!
!     --- VERIFICATION : affiche chaque valeur lue, UNE SEULE FOIS
!     (premier point materiel, tout premier increment de l'analyse) ---
      IF (KM.EQ.1 .AND. STEPTIME.EQ.0.0D0) THEN
        WRITE(*,*) '===== VUMAT : PROPS lues ====='
        WRITE(*,*) 'TEMPREF =', TEMPREF
        WRITE(*,*) 'CWLF1   =', CWLF1
        WRITE(*,*) 'CWLF2   =', CWLF2
        WRITE(*,*) 'A0EQ    =', A0EQ
        WRITE(*,*) 'A1EQ    =', A1EQ
        WRITE(*,*) 'A2EQ    =', A2EQ
        WRITE(*,*) 'B0EQ    =', B0EQ
        WRITE(*,*) 'B1EQ    =', B1EQ
        WRITE(*,*) 'KELAS   =', KELAS
        DO N_B = 1, N_BRANCHES
          WRITE(*,*) '--- Branche', N_B, '---'
          WRITE(*,*) '  A0NEQ =', A0NEQ(N_B)
          WRITE(*,*) '  A1NEQ =', A1NEQ(N_B)
          WRITE(*,*) '  A2NEQ =', A2NEQ(N_B)
          WRITE(*,*) '  B0NEQ =', B0NEQ(N_B)
          WRITE(*,*) '  B1NEQ =', B1NEQ(N_B)
          WRITE(*,*) '  KVIS  =', KVIS(N_B)
          WRITE(*,*) '  ETADEV=', ETADEV(N_B), ' (apres shift WLF)'
          WRITE(*,*) '  ETAVOL=', ETAVOL(N_B), ' (apres shift WLF)'
        END DO
        WRITE(*,*) '==============================='
      END IF
!
!       RECONSTRUCT DFGRD0 AND DFGRD1 FROM DEFGRADOLD/NEW
!       Abaqus/Explicit stores F row-major as 9 components:
!         (1,1),(2,2),(3,3),(1,2),(2,3),(3,1),(2,1),(3,2),(1,3)
!       for 3D with NDIR=3, NSHR=3
        DFGRD0(1,1) = DEFGRADOLD(KM,1)
        DFGRD0(2,2) = DEFGRADOLD(KM,2)
        DFGRD0(3,3) = DEFGRADOLD(KM,3)
        DFGRD0(1,2) = DEFGRADOLD(KM,4)
        DFGRD0(2,3) = DEFGRADOLD(KM,5)
        DFGRD0(3,1) = DEFGRADOLD(KM,6)
        DFGRD0(2,1) = DEFGRADOLD(KM,7)
        DFGRD0(3,2) = DEFGRADOLD(KM,8)
        DFGRD0(1,3) = DEFGRADOLD(KM,9)
!
        DFGRD1(1,1) = DEFGRADNEW(KM,1)
        DFGRD1(2,2) = DEFGRADNEW(KM,2)
        DFGRD1(3,3) = DEFGRADNEW(KM,3)
        DFGRD1(1,2) = DEFGRADNEW(KM,4)
        DFGRD1(2,3) = DEFGRADNEW(KM,5)
        DFGRD1(3,1) = DEFGRADNEW(KM,6)
        DFGRD1(2,1) = DEFGRADNEW(KM,7)
        DFGRD1(3,2) = DEFGRADNEW(KM,8)
        DFGRD1(1,3) = DEFGRADNEW(KM,9)
!
!       RECONSTRUCT UOLD AND UNEW FROM STRETCHOLD/NEW
!       STRETCHOLD/NEW contain the right stretch tensor U in the
!       corotational frame (Voigt: 11,22,33,12,23,13).
!       Used instead of DFGRD0/1 for NEQ branch update — DFGRD contains
!       the full rotation R which must NOT be mixed with BeOLD, which is
!       stored in the corotational frame of the previous increment.
!
        UOLD(1,1) = STRETCHOLD(KM,1)
        UOLD(2,2) = STRETCHOLD(KM,2)
        UOLD(3,3) = STRETCHOLD(KM,3)
        UOLD(1,2) = STRETCHOLD(KM,4)
        UOLD(2,1) = STRETCHOLD(KM,4)
        UOLD(2,3) = STRETCHOLD(KM,5)
        UOLD(3,2) = STRETCHOLD(KM,5)
        UOLD(1,3) = STRETCHOLD(KM,6)
        UOLD(3,1) = STRETCHOLD(KM,6)
!
        UNEW(1,1) = STRETCHNEW(KM,1)
        UNEW(2,2) = STRETCHNEW(KM,2)
        UNEW(3,3) = STRETCHNEW(KM,3)
        UNEW(1,2) = STRETCHNEW(KM,4)
        UNEW(2,1) = STRETCHNEW(KM,4)
        UNEW(2,3) = STRETCHNEW(KM,5)
        UNEW(3,2) = STRETCHNEW(KM,5)
        UNEW(1,3) = STRETCHNEW(KM,6)
        UNEW(3,1) = STRETCHNEW(KM,6)
!
!       CALCULATE JACOBIAN OF DEFORMATION GRADIENT
        DET = DFGRD1(1,1)*DFGRD1(2,2)*DFGRD1(3,3)
     1       -DFGRD1(1,2)*DFGRD1(2,1)*DFGRD1(3,3)
        IF(NSHR.EQ.3) THEN
          DET = DET + DFGRD1(1,2)*DFGRD1(2,3)*DFGRD1(3,1)
     1              + DFGRD1(1,3)*DFGRD1(3,2)*DFGRD1(2,1)
     2              - DFGRD1(1,3)*DFGRD1(3,1)*DFGRD1(2,2)
     3              - DFGRD1(2,3)*DFGRD1(3,2)*DFGRD1(1,1)
        END IF
!
!       FIX 6 — floor the Jacobian before it is ever used as a divisor
        IF (DET .LE. DETMIN) THEN
          WRITE(*,*) 'VUMAT WARNING: near-zero/negative Jacobian',
     1               ' KM=', KM, ' DET=', DET,
     2               ' — element is severely distorted.'
          DET = DETMIN
        END IF
!
!       VISCOELASTIC BRANCH PROPERTIES WITH WLF SHIFT
!       FIX 1 — BeOLD built from identity at STEPTIME=0, never read
!               from STATEOLD on the very first call of the analysis
!        write(*,*)'old',stateold
!        write(*,*),'new',statenew
	DO N_B = 1, N_BRANCHES

	IF (STATEOLD(KM, 1 + 6*(N_B-1)) .EQ. 0.0D0 .AND.
	1    STATEOLD(KM, 2 + 6*(N_B-1)) .EQ. 0.0D0 .AND.
	2    STATEOLD(KM, 3 + 6*(N_B-1)) .EQ. 0.0D0 .AND.
	3    STATEOLD(KM, 4 + 6*(N_B-1)) .EQ. 0.0D0 .AND.
	4    STATEOLD(KM, 5 + 6*(N_B-1)) .EQ. 0.0D0 .AND.
	5    STATEOLD(KM, 6 + 6*(N_B-1)) .EQ. 0.0D0) THEN
	    BeOLD(N_B,1,1) = ONE
	    BeOLD(N_B,2,2) = ONE
	    BeOLD(N_B,3,3) = ONE
	    BeOLD(N_B,1,2) = ZERO
	    BeOLD(N_B,2,1) = ZERO
	    BeOLD(N_B,1,3) = ZERO
	    BeOLD(N_B,3,1) = ZERO
	    BeOLD(N_B,2,3) = ZERO
	    BeOLD(N_B,3,2) = ZERO
	!   Seed STATENEW immediately so the identity survives if this is the
	!   only increment processed (e.g. initial stability check pass)
	    STATENEW(KM, 1 + 6*(N_B-1)) = ONE
	    STATENEW(KM, 2 + 6*(N_B-1)) = ONE
	    STATENEW(KM, 3 + 6*(N_B-1)) = ONE
	    STATENEW(KM, 4 + 6*(N_B-1)) = ZERO
	    STATENEW(KM, 5 + 6*(N_B-1)) = ZERO
	    STATENEW(KM, 6 + 6*(N_B-1)) = ZERO
	  ELSE
	    BeOLD(N_B,1,1) = STATEOLD(KM, 1 + 6*(N_B-1))
	    BeOLD(N_B,2,2) = STATEOLD(KM, 2 + 6*(N_B-1))
	    BeOLD(N_B,3,3) = STATEOLD(KM, 3 + 6*(N_B-1))
	    BeOLD(N_B,1,2) = STATEOLD(KM, 4 + 6*(N_B-1))
	    BeOLD(N_B,2,1) = STATEOLD(KM, 4 + 6*(N_B-1))
	    BeOLD(N_B,2,3) = STATEOLD(KM, 5 + 6*(N_B-1))
	    BeOLD(N_B,3,2) = STATEOLD(KM, 5 + 6*(N_B-1))
	    BeOLD(N_B,1,3) = STATEOLD(KM, 6 + 6*(N_B-1))
	    BeOLD(N_B,3,1) = STATEOLD(KM, 6 + 6*(N_B-1))
	  END IF

	END DO
! ---------------------------------------------------------------------
!     STEP 2 - ELASTIC TRIAL LEFT CAUCHY-GREEN TENSOR BeTR
!     NEQ-1/2 FIX: use UOLD/UNEW (corotational frame) instead of
!     DFGRD0/DFGRD1 (global frame, contains rotation R).
!     BeOLD is stored in the corotational frame of the previous
!     increment; UOLD is also in the corotational frame, so the
!     push-forward is frame-consistent throughout.
!     Since U is symmetric: CiOLD = UOLD * BeOLD^-1 * UOLD
!                           BeTR  = UNEW * CiOLD^-1  * UNEW
! ---------------------------------------------------------------------
        DO N_B = 1, N_BRANCHES
          CALL M33INV(BeOLD(N_B,:,:), BeOLDINV(N_B,:,:), OK_FLAG)
!         FIX 3 — stop cleanly instead of silently propagating zeros
          IF (.NOT. OK_FLAG) THEN
            WRITE(*,*) 'VUMAT ERROR: singular BeOLD, KM=', KM,
     1                 ' N_B=', N_B, ' — cannot invert.'
            CALL XPLB_EXIT
          END IF
!
          CiOLD(N_B,:,:) = MATMUL(UOLD,
     1                     MATMUL(BeOLDINV(N_B,:,:), UOLD))
!
          CALL M33INV(CiOLD(N_B,:,:), CiOLDINV(N_B,:,:), OK_FLAG)
          IF (.NOT. OK_FLAG) THEN
            WRITE(*,*) 'VUMAT ERROR: singular CiOLD, KM=', KM,
     1                 ' N_B=', N_B, ' — cannot invert.'
            CALL XPLB_EXIT
          END IF
!
          BeTR(N_B,:,:) = MATMUL(UNEW,
     1                    MATMUL(CiOLDINV(N_B,:,:), UNEW))
        END DO
!
! ---------------------------------------------------------------------
!     STEP 3 - LOCAL NEWTON RAPHSON FOR NEQ EVOLUTION EQUATION
! ---------------------------------------------------------------------
        DO N_B = 1, N_BRANCHES
!         COPY BeTR FOR EIGENDECOMPOSITION (DSYEVJ3 DESTROYS UPPER TRI)
          DO I = 1,3
            DO J = 1,3
              BeTR_(N_B,I,J) = BeTR(N_B,I,J)
            END DO
          END DO
          CALL DSYEVJ3(BeTR_(N_B,:,:), PDBeTR(N_B,:,:), PVBeTR(N_B,:),
     1                 OK_FLAG)
!         FIX 4 — stop cleanly on eigendecomposition non-convergence
          IF (.NOT. OK_FLAG) THEN
            WRITE(*,*) 'VUMAT ERROR: DSYEVJ3 did not converge, KM=',
     1                 KM, ' N_B=', N_B, ' (BeTR eigendecomposition).'
            WRITE(*,*) 'NB',N_B
            CALL XPLB_EXIT
          END IF
          PDBeTR(N_B,:,:) = TRANSPOSE(PDBeTR(N_B,:,:))
!
!         TRIAL LOGARITHMIC ELASTIC STRAIN
          DO I = 1,3
            EPSeTR(N_B,I) = ONE/TWO * LOG(PVBeTR(N_B,I))
          END DO
!
!         INITIALISE NEWTON RAPHSON
          DO I = 1,3
            PVBe(N_B,I) = PVBeTR(N_B,I)
            EPSe(N_B,I) = EPSeTR(N_B,I)
          END DO
          CONVERGED(N_B) = .FALSE.
!
!         PERFORMANCE: ETADEV/ETAVOL are material constants -- these two
!         reciprocals were previously recomputed via division on every
!         one of up to 200 iterations even though they never change
!         within a branch. Compute once here instead.
          INVDEV = ONE/(TWO*ETADEV(N_B))
          INVVOL = ONE/(THREE*ETAVOL(N_B))
!         Stagnation-detection checkpoint (see below)
          CHECKRES = -ONE
!
!         NEWTON RAPHSON ITERATION (MAX 200)
          DO ITER = 1, 200
!
            Je(N_B) = (PVBe(N_B,1)*PVBe(N_B,2)*PVBe(N_B,3))**(ONE/TWO)
!
!           PERFORMANCE: Je**(-2/3) is a fractional power (expensive --
!           effectively exp(log(x)*(-2/3)) under the hood), previously
!           recomputed 3x per iteration inside the loop below even
!           though it does not depend on I. Compute it once here.
            JeM23 = Je(N_B)**(-TWO/THREE)
            DO I = 1,3
              PVBeBAR(N_B,I) = JeM23 * PVBe(N_B,I)
            END DO
!-----------------------------------------------------------------------------
!           LAMBERT-DIANI-REY : ALPHA0 = dW/dI1 = exp(a0+a1*(I1-3)+a2*(I1-3)^2)
!           BETA = -dW/dI2 = - b0 / I2^(b1)   
!           ALPHA = f(I1)-I1 g(I2)
!-----------------------------------------------------------------------------
            I1NEQ(N_B) = PVBeBAR(N_B,1)+PVBeBAR(N_B,2)+PVBeBAR(N_B,3)
            I2NEQ(N_B) = PVBeBAR(N_B,1)*PVBeBAR(N_B,2) + PVBeBAR(N_B,1)*PVBeBAR(N_B,3) 
     1                 + PVBeBAR(N_B,2)*PVBeBAR(N_B,3)
            BETANEQ(N_B) = - B0NEQ(N_B)/I2NEQ(N_B)**B1NEQ(N_B)
            ALPHANEQ0(N_B) = EXP(A0NEQ(N_B)
     1                    + A1NEQ(N_B)*(I1NEQ(N_B)-THREE)
     2                    + A2NEQ(N_B)*(I1NEQ(N_B)-THREE)**TWO)
            ALPHANEQ(N_B) = ALPHANEQ0(N_B)
     1                    - I1NEQ(N_B)*BETANEQ(N_B)
!
!           DEVIATORIC NEQ KIRCHHOFF STRESS (PRINCIPAL VALUES)
!           alpha term (linear in Bbar) + beta term (quadratic in Bbar)
            PVTAUNEQD(N_B,1) = ALPHANEQ(N_B) *
     1              ((FOUR/THREE)*PVBeBAR(N_B,1)
     2               -(TWO/THREE)*PVBeBAR(N_B,2)
     3               -(TWO/THREE)*PVBeBAR(N_B,3))
     4              + BETANEQ(N_B) *
     5              ((FOUR/THREE)*(PVBeBAR(N_B,1)**TWO)
     6               -(TWO/THREE)*(PVBeBAR(N_B,2)**TWO)
     7               -(TWO/THREE)*(PVBeBAR(N_B,3)**TWO))
            PVTAUNEQD(N_B,2) = ALPHANEQ(N_B) *
     1              ((FOUR/THREE)*PVBeBAR(N_B,2)
     2               -(TWO/THREE)*PVBeBAR(N_B,3)
     3               -(TWO/THREE)*PVBeBAR(N_B,1))
     4              + BETANEQ(N_B) *
     5              ((FOUR/THREE)*(PVBeBAR(N_B,2)**TWO)
     6               -(TWO/THREE)*(PVBeBAR(N_B,3)**TWO)
     7               -(TWO/THREE)*(PVBeBAR(N_B,1)**TWO))
            PVTAUNEQD(N_B,3) = ALPHANEQ(N_B) *
     1              ((FOUR/THREE)*PVBeBAR(N_B,3)
     2               -(TWO/THREE)*PVBeBAR(N_B,1)
     3               -(TWO/THREE)*PVBeBAR(N_B,2))
     4              + BETANEQ(N_B) *
     5              ((FOUR/THREE)*(PVBeBAR(N_B,3)**TWO)
     6               -(TWO/THREE)*(PVBeBAR(N_B,1)**TWO)
     7               -(TWO/THREE)*(PVBeBAR(N_B,2)**TWO))
!
!           VOLUMETRIC NEQ KIRCHHOFF STRESS: U(J)=K/4*(J^2-2lnJ-1)
!           => tau_h = K/2*(J^2-1)
            PVTAUNEQH(N_B) = KVIS(N_B)/TWO*(Je(N_B)*Je(N_B) - ONE)
!
!           RESIDUAL VECTOR
            DO N = 1, 3
              RESVEC(N_B,N) = EPSe(N_B,N) - EPSeTR(N_B,N)
     1                      + DT *
     2                        (INVDEV*PVTAUNEQD(N_B,N)
     3                       + INVVOL*PVTAUNEQH(N_B))
            END DO
!
!           NORM OF RESIDUAL
            NORMRES(N_B) = (RESVEC(N_B,1)**TWO
     1                    + RESVEC(N_B,2)**TWO
     2                    + RESVEC(N_B,3)**TWO)**(ONE/TWO)
!
!           FIX 7 — explicit convergence flag, checked after the loop
            IF ((ITER.GT.1).AND.ABS(NORMRES(N_B)).LT.RESTOL) THEN
              CONVERGED(N_B) = .TRUE.
              EXIT
            END IF
!---------------------------------------------
! TO MODIFY if other strain energy density
!---------------------------------------------
            DALPHANEQDI1(N_B) = ALPHANEQ0(N_B) *
     1                    (A1NEQ(N_B) + TWO*A2NEQ(N_B)*(I1NEQ(N_B)-THREE))
     2                    - BETANEQ(N_B)
            DALPHANEQDI2(N_B) = I1NEQ(N_B) *
     1                    (BETANEQ(N_B)*B1NEQ(N_B)/I2NEQ(N_B))
            DBETANEQDI2(N_B) = -BETANEQ(N_B)*B1NEQ(N_B)/I2NEQ(N_B)
            DBETANEQDI1(N_B) = 0 ! BETANEQ depends on I2 only for this model)
!
!           DERIVATIVES FOR K MATRIX
            DI1eDEPSe(N_B,1) = (FOUR/THREE)*PVBeBAR(N_B,1)
     1                        -(TWO/THREE)*PVBeBAR(N_B,2)
     2                        -(TWO/THREE)*PVBeBAR(N_B,3)
            DI1eDEPSe(N_B,2) = (FOUR/THREE)*PVBeBAR(N_B,2)
     1                        -(TWO/THREE)*PVBeBAR(N_B,3)
     2                        -(TWO/THREE)*PVBeBAR(N_B,1)
            DI1eDEPSe(N_B,3) = (FOUR/THREE)*PVBeBAR(N_B,3)
     1                        -(TWO/THREE)*PVBeBAR(N_B,1)
     2                        -(TWO/THREE)*PVBeBAR(N_B,2)
            DI2eDEPSe(N_B,1) = (TWO/THREE)*PVBeBAR(N_B,1)*
     1                         (PVBeBAR(N_B,2)+PVBeBAR(N_B,3))
     2                        -(FOUR/THREE)*PVBeBAR(N_B,2)*PVBeBAR(N_B,3)
            DI2eDEPSe(N_B,2) = (TWO/THREE)*PVBeBAR(N_B,2)*
     1                         (PVBeBAR(N_B,3)+PVBeBAR(N_B,1))
     2                        -(FOUR/THREE)*PVBeBAR(N_B,3)*PVBeBAR(N_B,1)
            DI2eDEPSe(N_B,3) = (TWO/THREE)*PVBeBAR(N_B,3)*
     1                         (PVBeBAR(N_B,1)+PVBeBAR(N_B,2))
     2                        -(FOUR/THREE)*PVBeBAR(N_B,1)*PVBeBAR(N_B,2)
!
!           d(PVTAUNEQD)/dEPSe -- full product-rule form: derivative of
!           ALPHANEQ/BETANEQ (chain-ruled through I1NEQ,I2NEQ) times the
!           stress direction, PLUS the coefficient times the derivative
!           of the stress direction itself (both alpha- and beta- parts).
            DPVDEVTAUDEPSe(N_B,1,1) =
     1        (DALPHANEQDI1(N_B)*DI1eDEPSe(N_B,1)
     1        +DALPHANEQDI2(N_B)*DI2eDEPSe(N_B,1)) *
     2        ((FOUR/THREE)*PVBeBAR(N_B,1)
     2        -(TWO/THREE)*PVBeBAR(N_B,2)-(TWO/THREE)*PVBeBAR(N_B,3))
     3        + ALPHANEQ(N_B)*
     3        (((FOUR*FOUR)/NINE)*PVBeBAR(N_B,1)
     3        + (FOUR/NINE)*PVBeBAR(N_B,2) + (FOUR/NINE)*PVBeBAR(N_B,3))
     4        + (DBETANEQDI1(N_B)*DI1eDEPSe(N_B,1) 
     4            + DBETANEQDI2(N_B)*DI2eDEPSe(N_B,1)) *
     5        ((FOUR/THREE)*(PVBeBAR(N_B,1)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,2)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,3)**TWO))
     6        + BETANEQ(N_B)*
     6        (((FOUR*EIGHT)/NINE)*(PVBeBAR(N_B,1)**TWO)
     6        + (EIGHT/NINE)*(PVBeBAR(N_B,2)**TWO)
     6        + (EIGHT/NINE)*(PVBeBAR(N_B,3)**TWO))
            DPVDEVTAUDEPSe(N_B,2,2) =
     1        (DALPHANEQDI1(N_B)*DI1eDEPSe(N_B,2)
     1        +DALPHANEQDI2(N_B)*DI2eDEPSe(N_B,2)) *
     2        ((FOUR/THREE)*PVBeBAR(N_B,2)
     2        -(TWO/THREE)*PVBeBAR(N_B,3)-(TWO/THREE)*PVBeBAR(N_B,1))
     3        + ALPHANEQ(N_B)*
     3        (((FOUR*FOUR)/NINE)*PVBeBAR(N_B,2)
     3        + (FOUR/NINE)*PVBeBAR(N_B,3) + (FOUR/NINE)*PVBeBAR(N_B,1))
     4        + (DBETANEQDI1(N_B)*DI1eDEPSe(N_B,2) 
     4            + DBETANEQDI2(N_B)*DI2eDEPSe(N_B,2)) *
     5        ((FOUR/THREE)*(PVBeBAR(N_B,2)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,3)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,1)**TWO))
     6        + BETANEQ(N_B)*
     6        (((FOUR*EIGHT)/NINE)*(PVBeBAR(N_B,2)**TWO)
     6        + (EIGHT/NINE)*(PVBeBAR(N_B,3)**TWO)
     6        + (EIGHT/NINE)*(PVBeBAR(N_B,1)**TWO))
            DPVDEVTAUDEPSe(N_B,3,3) =
     1        (DALPHANEQDI1(N_B)*DI1eDEPSe(N_B,3)
     1        +DALPHANEQDI2(N_B)*DI2eDEPSe(N_B,3)) *
     2        ((FOUR/THREE)*PVBeBAR(N_B,3)
     2        -(TWO/THREE)*PVBeBAR(N_B,1)-(TWO/THREE)*PVBeBAR(N_B,2))
     3        + ALPHANEQ(N_B)*
     3        (((FOUR*FOUR)/NINE)*PVBeBAR(N_B,3)
     3        + (FOUR/NINE)*PVBeBAR(N_B,1) + (FOUR/NINE)*PVBeBAR(N_B,2))
     4        + (DBETANEQDI1(N_B)*DI1eDEPSe(N_B,3) 
     4           + DBETANEQDI2(N_B)*DI2eDEPSe(N_B,3)) *
     5        ((FOUR/THREE)*(PVBeBAR(N_B,3)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,1)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,2)**TWO))
     6        + BETANEQ(N_B)*
     6        (((FOUR*EIGHT)/NINE)*(PVBeBAR(N_B,3)**TWO)
     6        + (EIGHT/NINE)*(PVBeBAR(N_B,1)**TWO)
     6        + (EIGHT/NINE)*(PVBeBAR(N_B,2)**TWO))
            DPVDEVTAUDEPSe(N_B,1,2) =
     1        (DALPHANEQDI1(N_B)*DI1eDEPSe(N_B,2)
     1        +DALPHANEQDI2(N_B)*DI2eDEPSe(N_B,2)) *
     2        ((FOUR/THREE)*PVBeBAR(N_B,1)
     2        -(TWO/THREE)*PVBeBAR(N_B,2)-(TWO/THREE)*PVBeBAR(N_B,3))
     3        + ALPHANEQ(N_B)*
     3        ((FOUR/NINE)*PVBeBAR(N_B,3)
     3        - (EIGHT/NINE)*PVBeBAR(N_B,1) - (EIGHT/NINE)*PVBeBAR(N_B,2))
     4        + (DBETANEQDI1(N_B)*DI1eDEPSe(N_B,2) 
     4          + DBETANEQDI2(N_B)*DI2eDEPSe(N_B,2)) *
     5        ((FOUR/THREE)*(PVBeBAR(N_B,1)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,2)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,3)**TWO))
     6        + BETANEQ(N_B)*
     6        ((EIGHT/NINE)*(PVBeBAR(N_B,3)**TWO)
     6        - ((TWO*EIGHT)/NINE)*(PVBeBAR(N_B,1)**TWO)
     6        - ((TWO*EIGHT)/NINE)*(PVBeBAR(N_B,2)**TWO))
            DPVDEVTAUDEPSe(N_B,1,3) =
     1        (DALPHANEQDI1(N_B)*DI1eDEPSe(N_B,3)
     1        +DALPHANEQDI2(N_B)*DI2eDEPSe(N_B,3)) *
     2        ((FOUR/THREE)*PVBeBAR(N_B,1)
     2        -(TWO/THREE)*PVBeBAR(N_B,2)-(TWO/THREE)*PVBeBAR(N_B,3))
     3        + ALPHANEQ(N_B)*
     3        ((FOUR/NINE)*PVBeBAR(N_B,2)
     3        - (EIGHT/NINE)*PVBeBAR(N_B,3) - (EIGHT/NINE)*PVBeBAR(N_B,1))
     4        + (DBETANEQDI1(N_B)*DI1eDEPSe(N_B,3) 
     4             + DBETANEQDI2(N_B)*DI2eDEPSe(N_B,3)) *
     5        ((FOUR/THREE)*(PVBeBAR(N_B,1)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,2)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,3)**TWO))
     6        + BETANEQ(N_B)*
     6        ((EIGHT/NINE)*(PVBeBAR(N_B,2)**TWO)
     6        - ((TWO*EIGHT)/NINE)*(PVBeBAR(N_B,3)**TWO)
     6        - ((TWO*EIGHT)/NINE)*(PVBeBAR(N_B,1)**TWO))
            DPVDEVTAUDEPSe(N_B,2,3) =
     1        (DALPHANEQDI1(N_B)*DI1eDEPSe(N_B,3)
     1        +DALPHANEQDI2(N_B)*DI2eDEPSe(N_B,3)) *
     2        ((FOUR/THREE)*PVBeBAR(N_B,2)
     2        -(TWO/THREE)*PVBeBAR(N_B,3)-(TWO/THREE)*PVBeBAR(N_B,1))
     3        + ALPHANEQ(N_B)*
     3        ((FOUR/NINE)*PVBeBAR(N_B,1)
     3        - (EIGHT/NINE)*PVBeBAR(N_B,2) - (EIGHT/NINE)*PVBeBAR(N_B,3))
     4        + (DBETANEQDI1(N_B)*DI1eDEPSe(N_B,3) 
     4         + DBETANEQDI2(N_B)*DI2eDEPSe(N_B,3)) *
     5        ((FOUR/THREE)*(PVBeBAR(N_B,2)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,3)**TWO)
     5        -(TWO/THREE)*(PVBeBAR(N_B,1)**TWO))
     6        + BETANEQ(N_B)*
     6        ((EIGHT/NINE)*(PVBeBAR(N_B,1)**TWO)
     6        - ((TWO*EIGHT)/NINE)*(PVBeBAR(N_B,2)**TWO)
     6        - ((TWO*EIGHT)/NINE)*(PVBeBAR(N_B,3)**TWO))
            DPVDEVTAUDEPSe(N_B,2,1) = DPVDEVTAUDEPSe(N_B,1,2)
            DPVDEVTAUDEPSe(N_B,3,1) = DPVDEVTAUDEPSe(N_B,1,3)
            DPVDEVTAUDEPSe(N_B,3,2) = DPVDEVTAUDEPSe(N_B,2,3)
! _________________________________________________________
!         - Modification required when changing U(J) 
!         - Calculating d(PVTAUNEQD)/dEPSe
! ________________________________________________________
            DPVHYDTAUDEPSe(N_B) = KVIS(N_B)*Je(N_B)*Je(N_B)
!
!           K MATRIX
            DO I = 1,3
              DO J = 1,3
                KMAT(N_B,I,J) = IDT2(I,J)
     1                        + DT *
     2                          (INVDEV*
     3                           DPVDEVTAUDEPSe(N_B,I,J)
     4                          +INVVOL*
     5                           DPVHYDTAUDEPSe(N_B))
              END DO
            END DO
!
!           INVERT K AND UPDATE EPSe
            CALL M33INV(KMAT(N_B,:,:), KINV(N_B,:,:), OK_FLAG)
            IF (.NOT. OK_FLAG) THEN
              WRITE(*,*) 'VUMAT ERROR: singular K matrix in local NR,'
     1                   , ' KM=', KM, ' N_B=', N_B, ' ITER=', ITER
              CALL XPLB_EXIT
            END IF
!
            DO I = 1,3
              DELEPSe(N_B,I) = ZERO
              DO J = 1,3
                DELEPSe(N_B,I) = DELEPSe(N_B,I)
     1                         - KINV(N_B,I,J)*RESVEC(N_B,J)
              END DO
            END DO
!
!           STEP CAP (trust-region damping): a plain, undamped Newton
!           step can occasionally overshoot into an invalid region for
!           this potential (e.g. I2NEQ near zero/negative would blow up
!           I2NEQ**B1NEQ into NaN/Inf on the next iteration). VUMAT has
!           no PNEWDT-style escape hatch to cut the time increment the
!           way implicit UMAT does, so a bad local iterate here has
!           nowhere to go but XPLB_EXIT -- capping the step, standard
!           practice for return-mapping Newton schemes, keeps the
!           iterate in a sane neighbourhood without changing behavior
!           for the well-conditioned steps that are the normal case.
            STEPNORM = SQRT(DELEPSe(N_B,1)**TWO
     1                     + DELEPSe(N_B,2)**TWO
     2                     + DELEPSe(N_B,3)**TWO)
            IF (STEPNORM.GT.STEPCAP) THEN
              DO I = 1,3
                DELEPSe(N_B,I) = DELEPSe(N_B,I) * (STEPCAP/STEPNORM)
              END DO
            END IF
!
            DO I = 1,3
              EPSe(N_B,I) = EPSe(N_B,I) + DELEPSe(N_B,I)
              PVBe(N_B,I) = EXP(TWO*EPSe(N_B,I))
            END DO
!
!           STAGNATION DETECTION: a correctly-tangented Newton step
!           converges quadratically, so residual reduction should be
!           fast well before the 200-iteration cap. If the residual has
!           barely moved over the last STAGWINDOW iterations, this run
!           is diverging/stalling rather than slowly converging --
!           better to detect and report that at iteration ~20 than
!           silently burn through the remaining ~180 iterations before
!           failing at the cap anyway.
            IF (ITER.EQ.STAGCHECKSTART) THEN
              CHECKRES = NORMRES(N_B)
            ELSE IF (ITER.GT.STAGCHECKSTART
     1              .AND. MOD(ITER-STAGCHECKSTART,STAGWINDOW).EQ.0) THEN
              IF (NORMRES(N_B).GT.STAGTOL*CHECKRES) THEN
                WRITE(*,*) 'VUMAT ERROR: local NR stagnating '
     1                     ,'(residual not decreasing), KM=', KM,
     2                     ' N_B=', N_B, ' ITER=', ITER,
     3                     ' residual norm=', NORMRES(N_B)
                CALL XPLB_EXIT
              END IF
              CHECKRES = NORMRES(N_B)
            END IF
!
          END DO
!         END NEWTON RAPHSON
!
!         FIX 7 — non-convergence after 200 iterations stops cleanly
          IF (.NOT. CONVERGED(N_B)) THEN
            WRITE(*,*) 'VUMAT ERROR: local NR did not converge after',
     1                 ' 200 iterations. KM=', KM, ' N_B=', N_B,
     2                 ' final residual norm=', NORMRES(N_B)
            CALL XPLB_EXIT
          END IF
!
!         RECONSTRUCT Be IN STANDARD BASIS
          DO I=1,3
            DO J=1,3
              Be(N_B,J,I) = PVBe(N_B,1)*PDBeTR(N_B,1,J)*PDBeTR(N_B,1,I)
     1                    + PVBe(N_B,2)*PDBeTR(N_B,2,J)*PDBeTR(N_B,2,I)
     2                    + PVBe(N_B,3)*PDBeTR(N_B,3,J)*PDBeTR(N_B,3,I)
            END DO
          END DO
!
!         TOTAL NEQ KIRCHHOFF STRESS IN STANDARD BASIS
          DO I=1,3
            PVTAUNEQ(N_B,I) = PVTAUNEQD(N_B,I) + PVTAUNEQH(N_B)
            DO J=1,3
              PDTAUNEQ(N_B,J,I) = PDBeTR(N_B,J,I)
            END DO
          END DO
!
          DO I=1,3
            DO J=1,3
              TAUNEQD(N_B,J,I) =
     1          PVTAUNEQD(N_B,1)*PDTAUNEQ(N_B,1,J)*PDTAUNEQ(N_B,1,I)
     2         +PVTAUNEQD(N_B,2)*PDTAUNEQ(N_B,2,J)*PDTAUNEQ(N_B,2,I)
     3         +PVTAUNEQD(N_B,3)*PDTAUNEQ(N_B,3,J)*PDTAUNEQ(N_B,3,I)
              TAUNEQH(N_B,J,I) =
     1          PVTAUNEQH(N_B)*PDTAUNEQ(N_B,1,J)*PDTAUNEQ(N_B,1,I)
     2         +PVTAUNEQH(N_B)*PDTAUNEQ(N_B,2,J)*PDTAUNEQ(N_B,2,I)
     3         +PVTAUNEQH(N_B)*PDTAUNEQ(N_B,3,J)*PDTAUNEQ(N_B,3,I)
              TAUNEQ(N_B,J,I) = TAUNEQD(N_B,J,I) + TAUNEQH(N_B,J,I)
            END DO
          END DO
!
!         NEQ CAUCHY STRESS (DET already floored above — FIX 6)
          DO J=1,3
            DO K=1,3
              SIGMANEQ(N_B,J,K) = TAUNEQ(N_B,J,K)/DET
            END DO
          END DO
!
        END DO
!       END VISCOELASTIC BRANCH LOOP
!
! ---------------------------------------------------------------------
!     STEP 4 - UPDATE INTERNAL STATE VARIABLES (Be components)
! ---------------------------------------------------------------------
        DO N_B = 1, N_BRANCHES
          STATENEW(KM, 1 + 6*(N_B-1)) = Be(N_B,1,1)
          STATENEW(KM, 2 + 6*(N_B-1)) = Be(N_B,2,2)
          STATENEW(KM, 3 + 6*(N_B-1)) = Be(N_B,3,3)
          STATENEW(KM, 4 + 6*(N_B-1)) = Be(N_B,1,2)
          STATENEW(KM, 5 + 6*(N_B-1)) = Be(N_B,2,3)
          STATENEW(KM, 6 + 6*(N_B-1)) = Be(N_B,3,1)
        END DO
!
! ---------------------------------------------------------------------
!     STEP 5 - EQUILIBRIUM (EQ) CAUCHY STRESS
! ---------------------------------------------------------------------
!       FIX: build BTOT = U^2 in the corotational frame using STRETCHNEW
!       instead of F*F^T. STRETCHNEW contains U (right stretch tensor)
!       already in the corotational basis — no rotation correction needed.
!       Abaqus documentation explicitly recommends this formulation for
!       hyperelasticity in VUMAT (see VUMAT special considerations).
        BTOT(1,1) = STRETCHNEW(KM,1)
        BTOT(2,2) = STRETCHNEW(KM,2)
        BTOT(3,3) = STRETCHNEW(KM,3)
        BTOT(1,2) = STRETCHNEW(KM,4)
        BTOT(2,1) = STRETCHNEW(KM,4)
        BTOT(2,3) = STRETCHNEW(KM,5)
        BTOT(3,2) = STRETCHNEW(KM,5)
        BTOT(1,3) = STRETCHNEW(KM,6)
        BTOT(3,1) = STRETCHNEW(KM,6)
        BTOT = MATMUL(BTOT, BTOT)
        DO I=1,3
          DO J=1,3
            BTOT_(I,J) = BTOT(I,J)
          END DO
        END DO
        CALL DSYEVJ3(BTOT_, PDBTOT, PVBTOT, OK_FLAG)
!       FIX 4 — stop cleanly on eigendecomposition non-convergence
        IF (.NOT. OK_FLAG) THEN
          WRITE(*,*) 'VUMAT ERROR: DSYEVJ3 did not converge, KM=',
     1               KM, ' (BTOT equilibrium eigendecomposition).'
          CALL XPLB_EXIT
        END IF
        PDBTOT = TRANSPOSE(PDBTOT)
!
        DO J=1,3
          PVBBAR(J) = DET**(-TWO/THREE)*PVBTOT(J)
        END DO
!-----------------------------------------------------------------------------
!       ALPHAEQ = dW/dI1 + I1 dW/dI2
!       BETAEQ = - dW/dI2
!       LAMBERT-DIANI-REY (1999) law here 
!-----------------------------------------------------------------------------
        I1EQ = PVBBAR(1)+PVBBAR(2)+PVBBAR(3)
        I2EQ = (PVBBAR(1)*PVBBAR(2))+(PVBBAR(1)*PVBBAR(3))+(PVBBAR(2)*PVBBAR(3))
        BETAEQ = - B0EQ / I2EQ**B1EQ  
        ALPHAEQ0 = EXP(A0EQ + A1EQ*(I1EQ-THREE) + A2EQ*(I1EQ-THREE)**TWO)
        ALPHAEQ = ALPHAEQ0 - I1EQ * BETAEQ

!
!       EQ DEVIATORIC KIRCHHOFF STRESS
        PVTAUEQD(1) = ALPHAEQ*((FOUR/THREE)*PVBBAR(1)
     1              -(TWO/THREE)*PVBBAR(2)-(TWO/THREE)*PVBBAR(3))
     2              + BETAEQ*((FOUR/THREE)*(PVBBAR(1)**TWO)
     3              -(TWO/THREE)*(PVBBAR(2)**TWO)-(TWO/THREE)*(PVBBAR(3)**TWO))
        PVTAUEQD(2) = ALPHAEQ*((FOUR/THREE)*PVBBAR(2)
     1              -(TWO/THREE)*PVBBAR(3)-(TWO/THREE)*PVBBAR(1))
     2              + BETAEQ*((FOUR/THREE)*(PVBBAR(2)**TWO)
     3              -(TWO/THREE)*(PVBBAR(3)**TWO)-(TWO/THREE)*(PVBBAR(1)**TWO))
        PVTAUEQD(3) = ALPHAEQ*((FOUR/THREE)*PVBBAR(3)
     1              -(TWO/THREE)*PVBBAR(1)-(TWO/THREE)*PVBBAR(2))
     2              + BETAEQ*((FOUR/THREE)*(PVBBAR(3)**TWO)
     3              -(TWO/THREE)*(PVBBAR(1)**TWO)-(TWO/THREE)*(PVBBAR(2)**TWO))
!
!       EQ VOLUMETRIC KIRCHHOFF STRESS: same U(J) as NEQ branch
        PVTAUEQH = KELAS/TWO*(DET*DET - ONE)
!
        DO I=1,3
          PVTAUEQ(I) = PVTAUEQD(I) + PVTAUEQH
        END DO
!
!       EQ CAUCHY STRESS IN STANDARD BASIS (DET already floored)
        DO J=1,3
          DO K=1,3
            SIGMAEQD(K,J) = (PVTAUEQD(1)*PDBTOT(1,K)*PDBTOT(1,J)
     1                      +PVTAUEQD(2)*PDBTOT(2,K)*PDBTOT(2,J)
     2                      +PVTAUEQD(3)*PDBTOT(3,K)*PDBTOT(3,J))/DET
            SIGMAEQH(K,J) = (PVTAUEQH*PDBTOT(1,K)*PDBTOT(1,J)
     1                      +PVTAUEQH*PDBTOT(2,K)*PDBTOT(2,J)
     2                      +PVTAUEQH*PDBTOT(3,K)*PDBTOT(3,J))/DET
            SIGMAEQ(K,J)  = SIGMAEQD(K,J) + SIGMAEQH(K,J)
          END DO
        END DO
!
! ---------------------------------------------------------------------
!     STEP 6 - TOTAL CAUCHY STRESS (NO DAMAGE)
! ---------------------------------------------------------------------
        STRESSTOT = ZERO
        DO J=1,3
          DO K=1,3
            STRESSTOT(J,K) = SIGMAEQ(J,K)
            DO N_B = 1, N_BRANCHES
              STRESSTOT(J,K) = STRESSTOT(J,K) + SIGMANEQ(N_B,J,K)
            END DO
          END DO
        END DO
!
!       MAP TO VUMAT STRESS ARRAY (VOIGT: 11,22,33,12,23,13)
!       Note: VUMAT uses corotational frame — no objectivity correction needed
        STRESSNEW(KM,1) = STRESSTOT(1,1)
        STRESSNEW(KM,2) = STRESSTOT(2,2)
        STRESSNEW(KM,3) = STRESSTOT(3,3)
        STRESSNEW(KM,4) = STRESSTOT(1,2)
        STRESSNEW(KM,5) = STRESSTOT(2,3)
        STRESSNEW(KM,6) = STRESSTOT(1,3)
!
! ---------------------------------------------------------------------
!     STEP 7 - INTERNAL ENERGY UPDATE (required by Abaqus/Explicit)
! ---------------------------------------------------------------------
!     Approximate as stress:strain work increment using trapezoidal rule
!     Generalised to NDIR+NSHR components (FIX, minor robustness item)
	ENERINTERNNEW(KM) = ENERINTERNOLD(KM)
	ENERINELASNEW(KM) = ZERO
	DO I = 1, NDIR
           ENERINTERNNEW(KM) = ENERINTERNNEW(KM)
     1      +  (STRESSNEW(KM,I)+STRESSOLD(KM,I))/TWO * STRAININC(KM,I)
     2	    /DENSITY(KM)
	END DO
	DO I = NDIR+1, NDIR+NSHR
           ENERINTERNNEW(KM) = ENERINTERNNEW(KM)
     1      +  (STRESSNEW(KM,I)+STRESSOLD(KM,I))/TWO * STRAININC(KM,I)
     2	    * TWO / DENSITY(KM)
	END DO
!
      END DO
!     END MAIN LOOP OVER MATERIAL POINTS
!
      RETURN
      END SUBROUTINE VUMAT

! =====================================================================
!     UTILITY SUBROUTINES
! =====================================================================
! ---------------------------------------------------------------------
!     M33INV - Inverse of a 3x3 matrix
!     Source: David G. Simpson, NASA Goddard Space Flight Center
!     (unchanged from previous version — OK_FLAG already existed,
!      it is now checked by every caller — see FIX 3)
! ---------------------------------------------------------------------
      SUBROUTINE M33INV (A, AINV, OK_FLAG)
            IMPLICIT NONE
            DOUBLE PRECISION, DIMENSION(3,3), INTENT(IN)  :: A
            DOUBLE PRECISION, DIMENSION(3,3), INTENT(OUT) :: AINV
            LOGICAL, INTENT(OUT) :: OK_FLAG
            DOUBLE PRECISION, PARAMETER :: EPS = 1.0D-16
            DOUBLE PRECISION :: DET
            DOUBLE PRECISION, DIMENSION(3,3) :: COFACTOR
            DET = A(1,1)*(A(2,2)*A(3,3)-A(2,3)*A(3,2))
     1           -A(1,2)*(A(2,1)*A(3,3)-A(2,3)*A(3,1))
     2           +A(1,3)*(A(2,1)*A(3,2)-A(2,2)*A(3,1))
            IF (ABS(DET).LE.EPS) THEN
              AINV = 0.0D0
              OK_FLAG = .FALSE.
              RETURN
            END IF
            COFACTOR(1,1) = +(A(2,2)*A(3,3)-A(2,3)*A(3,2))
            COFACTOR(1,2) = -(A(2,1)*A(3,3)-A(2,3)*A(3,1))
            COFACTOR(1,3) = +(A(2,1)*A(3,2)-A(2,2)*A(3,1))
            COFACTOR(2,1) = -(A(1,2)*A(3,3)-A(1,3)*A(3,2))
            COFACTOR(2,2) = +(A(1,1)*A(3,3)-A(1,3)*A(3,1))
            COFACTOR(2,3) = -(A(1,1)*A(3,2)-A(1,2)*A(3,1))
            COFACTOR(3,1) = +(A(1,2)*A(2,3)-A(1,3)*A(2,2))
            COFACTOR(3,2) = -(A(1,1)*A(2,3)-A(1,3)*A(2,1))
            COFACTOR(3,3) = +(A(1,1)*A(2,2)-A(1,2)*A(2,1))
            AINV = TRANSPOSE(COFACTOR)/DET
            OK_FLAG = .TRUE.
            RETURN
      END SUBROUTINE M33INV

* ----------------------------------------------------------------------------
      SUBROUTINE DSYEVJ3(A, Q, W, OK_FLAG)
* Jacobi eigenvalue algorithm for symmetric 3x3 matrix
* From Kopp (2008) doi:10.1142/S0129183108012303
* FIX 4 — added OK_FLAG output; .FALSE. if the 50-sweep limit is hit
*         instead of only printing a message and returning partial results
* ----------------------------------------------------------------------------
      DOUBLE PRECISION A(3,3), Q(3,3), W(3)
      LOGICAL          OK_FLAG
      INTEGER          N
      PARAMETER        (N=3)
      DOUBLE PRECISION SD, SO, S, C, T, G, H, Z, THETA, THRESH
      INTEGER          I, X, Y, R
      OK_FLAG = .FALSE.
      DO 10 X = 1, N
        Q(X,X) = 1.0D0
        DO 11, Y = 1, X-1
          Q(X,Y) = 0.0D0
          Q(Y,X) = 0.0D0
   11   CONTINUE
   10 CONTINUE
      DO 20 X = 1, N
        W(X) = A(X,X)
   20 CONTINUE
      SD = 0.0D0
      DO 30 X = 1, N
        SD = SD + ABS(W(X))
   30 CONTINUE
      SD = SD**2
      DO 40 I = 1, 50
        SO = 0.0D0
        DO 50 X = 1, N
          DO 51 Y = X+1, N
            SO = SO + ABS(A(X,Y))
   51     CONTINUE
   50   CONTINUE
        IF (SO.EQ.0.0D0) THEN
          OK_FLAG = .TRUE.
          RETURN
        END IF
        IF (I.LT.4) THEN
          THRESH = 0.2D0*SO/N**2
        ELSE
          THRESH = 0.0D0
        END IF
        DO 60 X = 1, N
          DO 61 Y = X+1, N
            G = 100.0D0*(ABS(A(X,Y)))
            IF (I.GT.4 .AND. ABS(W(X))+G.EQ.ABS(W(X))
     $                 .AND. ABS(W(Y))+G.EQ.ABS(W(Y))) THEN
              A(X,Y) = 0.0D0
            ELSE IF (ABS(A(X,Y)).GT.THRESH) THEN
              H = W(Y) - W(X)
              IF (ABS(H)+G.EQ.ABS(H)) THEN
                T = A(X,Y)/H
              ELSE
                THETA = 0.5D0*H/A(X,Y)
                IF (THETA.LT.0.0D0) THEN
                  T = -1.0D0/(SQRT(1.0D0+THETA**2)-THETA)
                ELSE
                  T = 1.0D0/(SQRT(1.0D0+THETA**2)+THETA)
                END IF
              END IF
              C = 1.0D0/SQRT(1.0D0+T**2)
              S = T*C
              Z = T*A(X,Y)
              A(X,Y) = 0.0D0
              W(X) = W(X) - Z
              W(Y) = W(Y) + Z
              DO 70 R = 1, X-1
                T      = A(R,X)
                A(R,X) = C*T - S*A(R,Y)
                A(R,Y) = S*T + C*A(R,Y)
   70         CONTINUE
              DO 80 R = X+1, Y-1
                T      = A(X,R)
                A(X,R) = C*T - S*A(R,Y)
                A(R,Y) = S*T + C*A(R,Y)
   80         CONTINUE
              DO 90 R = Y+1, N
                T      = A(X,R)
                A(X,R) = C*T - S*A(Y,R)
                A(Y,R) = S*T + C*A(Y,R)
   90         CONTINUE
              DO 100 R = 1, N
                T      = Q(R,X)
                Q(R,X) = C*T - S*Q(R,Y)
                Q(R,Y) = S*T + C*Q(R,Y)
  100         CONTINUE
            END IF
   61     CONTINUE
   60   CONTINUE
   40 CONTINUE
!     FIX 4 — 50 sweeps exhausted without convergence: OK_FLAG stays .FALSE.
      WRITE(*,*) "DSYEVJ3: No convergence after 50 sweeps."
      END SUBROUTINE DSYEVJ3
