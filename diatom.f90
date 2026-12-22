module diatom_module
  !
  use accuracy
  use timer
  use functions, only : fanalytic_fieldT,define_complex_analytic_field
  use symmetry,  only : sym,SymmetryInitialize
  use Lobatto,   only : LobattoAbsWeights,derLobattoMat
  use me_numer,  only : ME_numerov
  !
  implicit none
  !                     by Lorenzo Lodi
  !                     Specifies variables needed for storing a temporary (scratch) copy
  !                     of the input (useful for jumping around).
  !
  integer             :: ierr
  logical             :: zDebug =.true.   ! switching off this parameter will suppress many internal checks and should speed up calculations but make them more risky
  character(len=wl)   :: line_buffer
  integer,parameter   :: max_input_lines=500000  ! maximum length (in lines) of input. 500,000 lines is plenty..
  !                                              ! to avoid feeding in GB of data by mistake.
  !
  ! main method used for solving the J=0 problem, i.e. to solve the one-dimentional Schrodinger equation.
  ! character(len=wl)   :: solution_method = "5POINTDIFFERENCES"  ! kinetic energy approximated by 5-point finite-diff. formula
  character(len=wl)   :: solution_method = "SINC"  ! kinetic energy approximated by sinc DVR
  !
  ! Type to describe different terms from the hamiltonian, e.g. potential energy, spin-orbit, <L^2>, <Lx>, <Ly> functions.
  !
  integer(ik),parameter   :: verbose=5
  integer(ik),parameter   :: Nobjects = 51  ! number of different terms of the Hamiltonian
  !                                          (poten,spinorbit,L2,LxLy,spinspin,spinspino,bobrot,spinrot,diabatic,
  !                                             lambda-opq,lambda-p2q)
  !
  ! In order to add a new field:
  ! 1. Change Nobjects
  ! 2. Add the name of the field to the CASE line where all fields are listed: case("SPIN-ORBIT","SPIN-ORBIT-X"....
  ! 3. Add the CASE-section describing the input of the new field
  ! 4. Add a similar CASE-section describing the input of the new field to the CASE("ABINITIO") part
  ! 5. Introduce a new name for the new field (object).
  ! 6. Define new array in type(fieldT),pointer .....
  ! 7. Add a new case to all cases where the fieds appear: at the end of the input subroutine,
  !    two times in in map_fields_onto_grid, in duo_j0, in sf_fitting
  ! 8. Add corresposponding check_and_print_coupling in map_fields_onto_grid
  ! 9. Add the corresponding name of the field to  "use diatom_module,only" in "refinement"
  !
  ! Current list of fields:
  !
  !        case (1) poten(iterm)
  !        case (2) spinorbit(iterm)
  !        case (3) l2(iterm)
  !        case (4) lxly(iterm)
  !        case (5) spinspin(iterm)
  !        case (6) spinspino(iterm)
  !        case (7) bobrot(iterm)
  !        case (8) spinrot(iterm)
  !        case (9) diabatic(iterm)
  !        case (10) lambdaopq(iterm)
  !        case (11) lambdap2q(iterm)
  !        case (12) lambdaq(iterm)
  !        case (13) nac(iterm)
  !        case (14) bobvib(iterm)
  !        case (15) lambdam(iterm)
  !        case (16) lambdan(iterm)
  !        case (17) spinorbit_eta(iterm)
  !        case (18) spinspin_theta(iterm)
  !        case (19 - 20) reserved
  !        case (21) hfcc1(1) for nucleus-1 Fermi contact, bF
  !        case (22) hfcc1(2) for nucleus-1 nuclear spin - orbit, a
  !        case (23) hfcc1(3) for nucleus-1 nuclear dipole - spin dipole, c
  !        case (24) hfcc1(4) for nucleus-1 nuclear dipole - spin dipole, d
  !        case (25) hfcc1(5) for nucleus-1 nuclear spin - rotation, cI
  !        case (26) hfcc1(6) for nucleus-1 nuclear spin - rotation, cIp
  !        case (27) hfcc1(7) for nucleus-1 electric quadrupole, eQq0
  !        case (28) hfcc1(8) for nucleus-1 electric quadrupole, eQq2
  !        case (29 - 30) reserved
  !        case (31) hfcc2(1) for nucleus-2 Fermi contact, bF
  !        case (32) hfcc2(2) for nucleus-2 nuclear spin - orbit, a
  !        case (33) hfcc2(3) for nucleus-2 nuclear dipole - spin dipole, c
  !        case (34) hfcc2(4) for nucleus-2 nuclear dipole - spin dipole, d
  !        case (35) hfcc2(5) for nucleus-2 nuclear spin - rotation, cI
  !        case (36) hfcc2(6) for nucleus-2 nuclear spin - rotation, cIp
  !        case (37) hfcc2(7) for nucleus-2 electric quadrupole, eQq0
  !        case (38) hfcc2(8) for nucleus-2 electric quadrupole, eQq2
  !        case (39 - 40) reserved
  !        case (41) hfcc12(1) for dipolar nuclear spin - spin, ii
  !        case (42) hfcc12(2) for scalar nuclear spin - spin, iis
  !        case (43 - 45) reserved
  !        case(Nobjects-5) magnetrot(iterm)
  !        case(Nobjects-4) magnetictm(iterm)
  !        case(Nobjects-3) quadrupoletm(iterm)
  !        case(Nobjects-2) abinitio(iterm)
  !        case(Nobjects-1) brot(iterm)
  !        case(Nobjects) dipoletm(iterm)
  !
  !
  ! Lorenzo Lodi: it is necessary to repeat the character length specification in the array contructor for Fortran2003 conformance
  character(len=wl),parameter :: CLASSNAMES(1:Nobjects)  = (/ character(len=wl):: &
    "POTEN","SPINORBIT", &
    "L2", "L+", &
    "SPIN-SPIN", &
    "SPIN-SPIN-O", &
    "BOBROT", &
    "SPIN-ROT", &
    "DIABATIC", &
    "LAMBDAOPQ", "LAMBDAP2Q","LAMBDAQ", &
    "NAC", &
    "BOBVIB", "LAMBDAM", "LAMBDAN", "SPIN-ORBIT-ETA", "SPIN-SPIN-THETA", "", "", & ! reserved
    "HFCC-BF-1", "HFCC-A-1", "HFCC-C-1", "HFCC-D-1", "HFCC-CI-1", "HFCC-CIP-1", "HFCC-EQQ0-1", "HFCC-EQQ2-1", "", "", & ! reserved
    "HFCC-BF-2", "HFCC-A-2", "HFCC-C-2", "HFCC-D-2", "HFCC-CI-2", "HFCC-CIP-2", "HFCC-EQQ0-2", "HFCC-EQQ2-2", "", "", & ! reserved
    "HFCC-II-12", "HFCC-IIS", "", "", "", & ! reserved
    "MAGNETROT",&
    "MAGNETIC",&
    "QUADRUPOLE", &
    "ABINITIO", &
    "BROT", &
    "DIPOLE"/)
  !
  ! Lorenzo Lodi
  ! What follows is a bunch of temporary variables needed for computation of derivatives of pecs and other curves
  real(kind=rk) :: fmmm,fmm,fm,f0,fp,fpp,fppp ! value of PEC on grid stencil
  real(kind=rk) :: der1, der2, der3, der4     ! derivatives
  real(kind=rk), parameter :: thresh_rel_err_min_x = 1e-13_rk ! threshold (relative error) for convergence of minimum of PEC
  integer(kind=ik), parameter       :: max_iter_min_search=20  ! maximum number of iterations for finding minimum of PEC
  real(kind=rk), parameter :: h=2e-3_rk ! `h' is the step size in ang. for computing numerical derivatives of pecs
  real(kind=rk) :: x0, x1 ! generic tmp variables

  ! Lorenzo Lodi -- text variables containing the symbols of the two atoms. The following formats are supported:
  !              1) Chemical symbol. E.g.  C, O, Na, Sc, Fe ....
  !              2) Chemical symbol - atomic number, e.g.: C-14, O-16, Na-23
  character(len=15) :: symbol1="Undefined", symbol2="Undefined"
  !
  ! Andrei
  real(kind=rk), allocatable :: factorials_lookup(:)
  !
  !
  type symmetryT
    !
    integer(ik) :: gu = 0
    integer(ik) :: pm = 0
    !
  end type symmetryT
  !
  ! type describing the parameter geneology
  !
  type linkT
    !
    integer(ik) :: iobject
    integer(ik) :: ifield
    integer(ik) :: iparam
    !
  end type linkT
  !
  ! type describing the parameter fitting range
  !
  type rangeT
    !
    real(rk) :: min = -safe_max
    real(rk) :: max =  safe_max
    logical  :: set = .false.
    !
  end type rangeT
  !
  type braketT
    integer(ik) :: ilambda = 0.0_rk
    integer(ik) :: jlambda = 0.0_rk
    real(rk) :: sigmai = 0.0_rk
    real(rk) :: sigmaj = 0.0_rk
    real(rk) :: value = 0.0_rk
  end type braketT
  !
  ! files with the eigenvectors
  !
  type  eigenfileT
    !
    character(len=cl)  :: dscr       ! file with fingeprints and descriptions of each levels + energy values
    character(len=cl)  :: primitives ! file with the primitive quantum numbres
    character(len=cl)  :: vectors = 'eigen'    ! eigenvectors stored here
    !
  end type  eigenfileT
  !
  type weightT
    character(cl) :: wtype = 'GRID'
    real(rk) :: alpha = 0.001_rk
    real(rk) :: Vtop = 10000.0_rk
  end type weightT
  !
  integer(ik), parameter :: bad_value=-10000    ! default `impossible' value for some quantum numbers
  !
  type fieldT
    !
    character(len=cl)    :: name='(unnamed)' ! Identifying name of the function (default to avoid garbled outputs)
    character(len=cl)    :: type='NONE'  ! Identifying type of the function
    character(len=cl)    :: class='NONE' ! Identifying class of the function (poten, spinorbit,dipole,abinitio etc)
    character(len=cl),pointer  :: sub_type(:) => null()  ! Identifying type of sub-functions (used for coupled representations)
    !
    ! variable used for GRID curves to specify interpolation and extrapolation  options
    !
    character(len=cl)    :: interpolation_type='CUBICSPLINES'
    !
    !character(len=cl)    :: interpolation_type='QUINTICSPLINES'
    !
    integer(ik)          :: iref=0       ! reference number of the term as given in input (bra in case of the coupling)
    integer(ik)          :: jref=0       ! reference number of the coupling term as given in input (ket in case of the coupling)
    integer(ik)          :: istate       ! the actual state number (bra in case of the coupling)
    integer(ik)          :: jstate       ! the actual state number (ket in case of the coupling)
    character(len=cl)    :: iTAG         ! reference State TAG of the term as given in input (bra in case of the coupling), used to identify a state in the input
    character(len=cl)    :: jTAG         ! reference State TAG of the term as given in input (ket in case of the coupling)
    integer(ik)          :: Nterms       ! Number of terms or grid points
    integer(ik)          :: Nsubfunctions=0  ! Number of sub-functions
    integer(ik),pointer  :: Nsub_terms(:)=>null()  ! Number of terms of sub-functions, used for coupled representations
    integer(ik)          :: Lambda =bad_value     ! identification of the electronic state Lambda
    integer(ik)          :: Lambdaj=bad_value     ! identification of the electronic state Lambda (ket)
    integer(ik)          :: multi        ! identification of the electronic spin (bra for the coupling)
    integer(ik)          :: jmulti       ! identification of the ket-multiplicity
    real(rk)             :: sigmai=real(bad_value,rk)    ! the bra-projection of the spin
    real(rk)             :: sigmaj=real(bad_value,rk)    ! the ket-projection of the spin
    real(rk)             :: spini        ! electronic spin (bra component for couplings)
    real(rk)             :: spinj        ! electronic spin of the ket vector for couplings
    real(rk)             :: omegai       ! projection of J
    real(rk)             :: omegaj       ! projection of J
    integer(ik)          :: iomega       ! additional QN
    integer(ik)          :: jomega       ! additional QN
    integer(ik)          :: ilevel       ! additional QN
    integer(ik)          :: jlevel       ! additional QN
    complex(rk)          :: complex_f=(1._rk,0._rk)  ! defines if the term is imaginary or real
    real(rk)             :: factor=1.0_rk      ! defines if the term is imaginary or real
    real(rk)             :: fit_factor=1.0     ! defines if the term is imaginary or real
    real(rk),pointer     :: value(:)=>null()   ! Expansion parameter or grid values from the input
    type(symmetryT)      :: parity       ! parity of the electronic state as defined by the molecular inversion (g,u),
    !                                        or laboratory inversion (+,-)
    real(rk),pointer     :: gridvalue(:) ! Expansion parameter or a grid value on the grid used inside the program
    real(rk),pointer     :: weight(:)    ! fit (1) or no fit (0)
    real(rk),pointer     :: grid(:)      ! grid value
    real(rk),pointer     :: matelem(:,:)=>null() ! matrix elements (null by default, checked with associated() in the Omega code)
    real(rk)             :: refvalue = 0 ! reference value will be used as a shift to be applied to the ab initio function used
    !                                         for the fitting constraints
    character(len=cl),pointer :: forcename(:) ! The parameter name
    integer(ik)          :: nbrakets=0   ! total number of different combinations of lambda and sigma in matrix elements (maximum 4)
    type(braketT)        :: braket(4)   ! here all possible combinations of values <+/-lambda,+/-sigma|A|+/-lambdaj,+/-sigma>
    !                                                                                                                  can be listed
    integer(ik)          :: imin         ! grid point index at which a potential energy curve is minimum
    real(rk)             :: Vimin        ! V(imin), minimum of potential energy curve on the grid in cm-1
    real(rk)             :: rimin        ! r_imin, r of the minimum of potential energy curve on the grid
    integer(ik)          :: imax         ! grid point index at which a potential energy curve is maximum
    real(rk)             :: Vimax        ! V(imax), maximum of potential energy curve on the grid in cm-1
    logical              :: zHasMinimum =.true.  ! whether a potential energy curve has a minimum
    real(rk)             :: re   ! pecs only: minimum for given pec, in angstroms.
    real(rk)             :: V0   ! pecs only: V(re)    , in cm-1
    real(rk)             :: V1   ! pecs only: V'(re)   , in cm-1 / angstroms (should be zero).
    real(rk)             :: V2   ! pecs only: V''(re)  , in cm-1  / angstroms**2.
    real(rk)             :: V3   ! pecs only: V'''(re) , in cm-1  / angstroms**3.
    real(rk)             :: V4   ! pecs only: V''''(re), in cm-1  / angstroms**4.
    real(rk)             :: we   ! pecs only: harmonic vibrational freq, cm-1.
    real(rk)             :: B0   ! pecs only: v=0 vibrational constant vibrational, cm-1.
    real(rk)             :: xe   ! pecs only: anharmonicity constant (pure number)
    real(rk)             :: alphae   ! pecs only: Coriolis coupling constant, cm-1.
    real(rk)             :: Debar    ! pecs only: Centrifugal distortion constant, cm-1.
    real(rk)             :: Y00      ! pecs only: ZPE correction, cm-1.
    real(rk)             :: Omega_min  !  pecs only: minimum physically possible value for |Omega|=|Lambda+Sigma|
    real(rk)             :: approxEJ0    !  pecs only: approximate J=0, v=0 energy (no couplings)
    real(rk)             :: approxEJmin  !  pecs only: approximate J=Jmin, v=0 energy (no couplings)
    procedure (fanalytic_fieldT),pointer, nopass :: fanalytic_field => null()
    !
    type(linkT),pointer   :: link(:)       ! address to link with the fitting parameter in a different object in the fit
    logical               :: morphing = .false.    ! When morphing is the field is used to morph the ab initio couterpart
    !                                                towards the final object
    logical               :: molpro = .false.      ! The object is given in the molpro representaion (|x> and |y>)
    integer(ik)           :: ix_lz_y = 1000        ! The value of the matrix element (-I)<x|Lz|y> for i-state, 1000 is for undefined
    integer(ik)           :: jx_lz_y = 1000        ! The value of the matrix element (-I)<x|Lz|y> for j-state, 1000 is for undefined
    type(weightT)         :: weighting             ! When morphing is the field is used to morph the ab initio couterpart
    !
    character(len=cl)     :: integration_method='DVR-SINC' ! Identifying the type of the integration method used specifically for this field, DVR-SINC default
    !
    real(rk)              :: adjust_val = 0.0_rk
    real(rk)              :: asymptote = 0.0_rk      ! reference asymptote energy used e.g. in the renormalisation of the continuum wavefunctions to sin(kr)
    logical               :: adjust = .false.        ! Add constant adjust_val to all fields
    integer(ik)           :: iabi = 0                ! abinitio field's id if associated
    type(rangeT),pointer  :: fit_range(:)            ! fitting range, min..max
    !
  end type fieldT
  !
  type FieldListT
    TYPE(fieldT), POINTER :: field(:)
    INTEGER :: num_field = 0
    PROCEDURE(), POINTER, NOPASS :: hfcc_matrix_element => NULL()
  end type FieldListT

  type jobT
    logical             :: select_gamma(4) ! the diagonalization will be done only for selected gamma's
    integer(ik)         :: nroots(4)=1e9_rk ! number of the roots to be found in variational diagonalization with syevr
    integer(ik)         :: maxiter = 1000  ! maximal number of iterations in arpack
    real(rk)            :: tolerance = 0.0_rk   ! tolerance for arpack diagonalization, 0 means the machine accuracy
    real(rk)            :: upper_ener = 1e9_rk  ! upper energy limit for the eigenvalues found by diagonalization with syevr
    real(rk)            :: thresh = -1e-18_rk   ! thresh of general use
    real(rk)            :: zpe=0.0_rk             ! zero-point-energy
    logical             :: shift_to_zpe = .true. !
    character(len=cl)   :: diagonalizer = 'SYEV'
    character(len=cl)   :: molecule = 'H2'
    character(len=cl)   :: contraction = 'VIB' ! contraction
    character(len=cl)   :: omega_derivatives = 'FD' ! Omega contraction: method for dU/dr (NACs): FD (9-point finite
    !                                                   differences, default) or SPECTRAL (Lobatto grid only)
    logical             :: omega_coupled = .false.  ! Omega contraction: the J=0 vibrational basis set from the coupled-channel
    !                                                 problems (adiabatic Omega-PECs+NACs+DBOC) for each Omega (COUPLED)
    !                                                 instead of the single-channel problems (UNCOUPLED, default)
    real(rk),pointer    :: vibenermax(:)    !     contraction parameter: energy
    integer(ik),pointer :: vibmax(:)           !     contraction parameter: vibration quantum
    real(rk)            :: potmin              ! absolute minimum of the PEC with the lowest rotational-vibrational state
    logical             :: zShiftPECsToZero = .true.
    logical             :: zEchoInput = .true.
    logical             :: zExclude_JS_coupling =.false. ! If set to true will disable J.S coupling (aka S-uncoupling)
    integer(ik)         :: total_parameters =0  !  total number of parameters used to define different hamiltonian fields
    real(rk)            :: degen_threshold = 1e-6_rk
    real(rk),pointer    :: j_list(:)     ! J values processed
    integer(ik)         :: nJ = 1        ! Number of J values processed
    character(len=cl)   :: IO_eigen = 'NONE'   ! we can either SAVE to or READ from the eigenfunctions from an external file
    logical             :: IO_eigen_ascii=.false.
    character(len=cl)   :: IO_density = 'NONE'  ! we can SAVE reduced density to an external file
    character(len=cl)   :: IO_dipole = 'NONE'  ! we can either SAVE to or READ from an external file the dipole moment
    character(len=cl)   :: basis_set = 'NONE'   ! we can keep the vibrational basis functions for further usage
    !                                                matrix elements on the contr. basis
    type(eigenfileT)    :: eigenfile
    character(len=cl)   :: symmetry = 'CS(M)'    ! molecular symmetry
    real(rk)   :: diag_L2_fact = 1._rk    ! specifies the convention used for the diagonal contribution
    !  due to L^2 = LxLx+LyLy+LzLz
    logical,pointer     :: isym_do(:)     ! process or not the symmetry in question
    logical             :: intensity      ! switch on the intensity calculations
    logical             :: print_vibrational_energies_to_file = .false. ! if .true. prints to file
    logical             :: print_rovibronic_energies_to_file = .false. ! if .true. prints to file
    logical             :: print_pecs_and_couplings_to_file = .false. ! if .true. prints to file
    logical             :: assign_v_by_count = .true.
    logical             :: legacy_version = .false.
    !
  end type jobT
  !
  type gridT
    integer(ik)   :: npoints = 1000       ! grid size
    real(rk)      :: rmin = 1.0,rmax=3.00 ! range of the grid
    real(rk)      :: step = 1e-2          ! step size
    real(rk)      :: alpha = 0.2          ! grid parameter
    real(rk)      :: re = 1.0             ! grid parameter
    integer(ik)   :: nsub = 0             ! grid type parameter (0=uniformly spaced)
    real(rk),pointer :: r(:)=>null()      ! the molecular geometry at the grid point
  end type gridT

  type quantaT
    real(rk) :: I1 ! nuclear spin 1
    real(rk) :: I2 ! nuclear spin 2
    real(rk) :: Itot ! total nuclear spin (e.g. D2: Itot=0, 1, 2)
    real(rk) :: F1  ! \hat{F1} = \hat{I1} + \hat{J}
    real(rk) :: Ftot ! \hat{F} = \hat{F1} + \hat{I2}
    INTEGER(ik) :: index_F1 ! index of the F1 in F1_list
    INTEGER(ik) :: index_Ftot ! index of the Ftot in Ftot_list
    real(rk)     :: Jrot       ! J - real
    integer(ik)  :: irot       ! index of the J value in J_list
    integer(ik)  :: istate     ! e-state
    integer(ik)  :: imulti     ! imulti = 1,..,multiplicity
    real(rk)     :: sigma      ! spin-projection = -spin,-spin+1,..,spin-1,spin
    real(rk)     :: omega      ! sigma+lambda
    real(rk)     :: spin       ! spin
    integer(ik)  :: ilambda    ! ilambda
    integer(ik)  :: v  = 0     ! vibrational quantum
    integer(ik)  :: ivib = 1   ! vibrational quantum number counting all vib-contracted states
    integer(ik)  :: ilevel = 1  ! primitive quantum
    integer(ik)  :: iroot       ! running number
    integer(ik)  :: iF_ID        ! running number within the same hyperfine F block
    integer(ik)  :: iJ_ID       ! running number within the same J
    integer(ik)  :: iparity = 0
    integer(ik)  :: igamma = 1
    integer(ik)  :: iomega = 1   ! countig number of omega
    character(len=cl) :: name    ! Identifying name of the  function
    logical      :: bound = .true.     ! is this state bound or unbound
    real(rk)     :: r_exp = -small_    ! expectation value of the bond length 
    real(rk)     :: epsilon = -small_  ! integrated unbound density 
    character(len=cl) :: iTAG         ! reference State TAG of the term as given in input (bra in case of the coupling), used to identify a state in the input
  end type quantaT
  !
  type eigenT
    real(rk),pointer :: vect(:,:)      ! the eigenvector in the J=0 contracted representaion
    real(rk),pointer :: val(:)         ! the eigenvalue
    type(quantaT),pointer ::quanta(:)  ! the quantum numbers
    integer(ik)      :: Nlevels
    integer(ik)      :: Ndimen
    integer(ik)      :: Nbound
  end type eigenT
  !
  type basisT
    type(quantaT),pointer :: icontr(:)  ! the quantum numbers
    integer(ik)           :: Ndimen
  end type basisT
  !
  type actionT
    !
    logical :: fitting       = .false.
    logical :: intensity     = .false.
    logical :: frequency     = .false.
    logical :: matelem       = .false.
    logical :: raman         = .false.
    logical :: magdipole     = .false.
    logical :: quadrupole    = .false.
    logical :: RWF           = .false.
    logical :: overlap       = .false.
    logical :: hyperfine     = .false.
    logical :: save_eigen_J  = .false.

    !
  end type actionT
  !
  type obsT
    !
    real(rk)      :: Jrot
    real(rk)      :: Jrot_      ! J - real (lower)
    integer(ik)   :: irot       ! index of the J value in J_list
    integer(ik)   :: irot_
    integer(ik)   :: symmetry
    integer(ik)   :: N
    integer(ik)   :: N_         ! N lower
    integer(ik)   :: iparity
    integer(ik)   :: iparity_   ! parity +/- (0,1) of the lower state lower
    real(rk)      :: energy
    real(rk)      :: frequency
    real(rk)      :: weight
    type(quantaT) :: quanta
    type(quantaT) :: quanta_  ! quantum numbers of the lower state
    !
  end type obsT
  type thresholdsT
    real(rk) :: intensity    = -1e0    ! threshold defining the output intensities
    real(rk) :: linestrength = -1e0    ! threshold defining the output linestrength
    real(rk) :: dipole       = -1e0    ! threshold defining the output linestrength
    real(rk) :: quadrupole   = -1e0    ! threshold defining the output linestrength
    real(rk) :: coeff        = -1e0    ! threshold defining the eigenfunction coefficients
    ! taken into account in the matrix elements evaluation.
    ! calculated at the edge of the box whioch must be small for bound states
    real(rk) :: deltaR_dens = 0.5_rk   ! small interval for computing the state density (Angstrom)
    real(rk),pointer :: bound_density(:) ! threshold defining the unbound state density
    real(rk),pointer :: bound_aver_density(:) ! is bound_density/deltaR_dens
    real(rk),pointer :: bound_rmax(:)    ! threshold defining the unbound state based on the expectatiob value of the bond length
    !
  end type thresholdsT
  !
  type landeT
    real, allocatable :: ar(:)
  end type landeT
  !
  type IntensityT
    logical             :: do = .false.     ! process (.true.) or not (.false.) the intensity (or TM) calculations
    character(cl)       :: action = "ABSORPTION"    ! type of the intensity calculations:
    ! absorption (default), emission, tm (transition moments),
    !  raman, and so on.
    real(rk)            :: temperature=3000.0_rk  ! temperature in K
    real(rk)            :: part_func=0      ! partition function
    real(rk)            :: ZPE=0            ! zero point energy
    type(thresholdsT)   :: threshold        ! different thresholds
    real(rk),pointer    :: gns(:)           ! nuclear stat. weights
    integer(ik),pointer :: isym_pairs(:)    ! numbers defining symmetry pairs with allowed transitions, analogous to gns
    real(rk)            :: freq_window(1:2) ! frequency window (1/cm)
    real(rk)            :: erange_low(1:2)  ! energy range for the lower state
    real(rk)            :: erange_upp(1:2)  ! energy range for the upper state
    real(rk)            :: J(1:2)           ! range of J-values, from..to; in order to avoid double counting of transitions
    ! in the calculations it is always assumed that
    ! J1<=J_lower<=J2 and J1<=J_upper<J2;
    !
    type(quantaT) :: lower                   ! lower state range of the quantun numbers employed
    type(quantaT) :: upper                   ! upper state range of the quantun numbers employed
    ! in intensity calculations; (imode,1:2),
    ! where 1 stands for the beginning and 2 for the end.
    !
    integer(ik)         :: swap_size    = 0       ! the number of vectors to keep in memory
    character(cl)       :: swap = "NONE"          ! whether save the compacted vectors or read
    character(cl)       :: swap_file  ="compress" ! where swap the compacted eigenvectors to
    character(cl)       :: linelist_file="NONE"   ! filename for the line list (filename.states and filename.trans)
    integer(ik)         :: int_increm = 1e9       ! used to print out the lower energies needed to select int_increm intensities
    real(rk)            :: factor = 1.0d0         ! factor <1 to be applied the maxsize of the vector adn thus to be shrunk
    logical             :: matelem =.false.       ! switch for the line-strenth-type matelems  (matrix elements of the dipole moment)
    logical             :: lande_calc = .false.   ! checks whether calculation for Lande should be conducted
    logical             :: overlap = .false.      ! print out overlap integrals (Franck-Condon)
    logical             :: tdm      = .true.      ! print out dipole transition moments
    logical             :: tqm      = .false.     ! print out quadrupole transition moments
    integer(ik)         :: Npoints = 10           ! used for cross sections grids
    real(rk)            :: gamma = 0.05_rk        ! Lorentzian FWHM, needed for cross-sections
    integer(ik)         :: N_RWF_order  = 1       ! Expansion order of the matrix fraction needed for RWF
    character(cl)       :: RWF_type="GAUSSIAN"    ! Type of RWH
    logical             :: renorm = .false.       ! renormalize the continuum/unbound wavefunctions to sin(kr) for r -> infty
    logical             :: bound = .false.        ! filter bound states
    logical             :: unbound = .false.      ! filter to process unbound lower and upper states
    logical             :: unbound_upper = .false. ! filter to process unbound upper states only
    logical             :: unbound_lower = .false. ! filter to process unbound lower states only
    logical             :: bound_filter = .false. ! switching the bound/unbound filter 
    logical             :: interpolate = .false.  ! use interpolation of Einstein coefficients on a grid of frequencies 
    logical             :: states_only = .false.  ! Only .states file is generated while .trans is skipped. Equivalent to setting negative freq-window
    real(rk)            :: asymptote=safe_max     ! Lowest asymptote
    logical             :: use_bound_rmax = .false.   ! flag to use <r> for unbound determination 
    logical             :: bound_eps_print = .false.  ! flag to print unbound density
    logical             :: use_fitting = .false.  ! using fitting functionality for intensity selections
                                                  ! when computing and for fitting (some day)
    !
  end type IntensityT
  !
  type matrixT
    !
    real(rk),pointer    :: matrix(:,:)
    real(rk),pointer    :: U(:,:)
    integer(ik),pointer :: irec(:)
    !
  end type matrixT
  !
  type fittingT
    !
    logical              :: run
    integer(ik)          :: nJ = 1        ! Number of J values processed
    real(rk),pointer     :: j_list(:)     ! J-values processed in the fit
    integer(ik)          :: iparam(1:2) = (/1,100000/)
    integer(ik)          :: itermax = 500
    integer(ik)          :: Nenergies = 1
    integer(ik)          :: parmax =0          ! total number of all parameters used
    real(rk)             :: factor = 1.0_rk
    real(rk)             :: target_rms = 1e-8
    real(rk)             :: robust = 0
    character(len=cl)    :: geom_file = 'pot.fit'
    character(len=cl)    :: output_file = 'fitting'
    character(len=cl)    :: fit_type = 'LINUR'      ! to switch between fitting methods.
    character(len=cl)    :: weighting = 'WEIGHTS'   ! 'WEIGHTS' (default) or 'UNCERTAINTIES'/'UNCERTAINTY' (1/unc)
    real(rk)             :: threshold_coeff    = -1e-18
    real(rk)             :: threshold_lock     = -1e-18
    real(rk)             :: threshold_obs_calc  = -1e-16
    real(rk)             :: svd_tol  = 1.0d-2
    real(rk)             :: zpe=0
    logical              :: shift_to_zpe = .true.   !
    real(rk)             :: fit_scaling=1.0_rk         ! scaling the fitting correction with this factor >0 and <1
    integer(ik)          :: linear_search = 0 ! use linear scaling to achieve better convergence with the Armijo condition
    type(obsT),pointer   :: obs(:)           ! experimental data
    !
    !type(paramT),pointer :: param(:)         ! fitting parameters
    !
  end type fittingT
  !
  type fieldmapT
    integer(ik)          :: Nfields
  end type fieldmapT
  !
  ! This type is designed for the Omega-state representations
  type Omega_gridT
    integer(ik)      :: Nstates
    real(rk)         :: omega
    real(rk),pointer :: energy(:,:)=>null()      ! the Omega-potential energy at each grid point
    real(rk),pointer :: vector(:,:,:)=>null()      ! the Omega-vector at each grid point in the lambda-sigma space
    type(quantaT),pointer ::  QN(:)=>null()  ! quantum numbers
    type(quantaT),pointer ::  basis(:)=>null()  ! basis set
    real(rk),pointer :: mat(:,:)=>null()    ! the Omega-U matrix 
  end type Omega_gridT
  !
  ! This type is  for the vibronic contacted eigensolutions in Omega represetation
  type contract_solT
    integer(ik)      :: Ndimen
    real(rk),pointer :: Energy(:)
    real(rk),pointer :: vector(:,:)=>null()         ! the Omega-vector at each grid point in the lambda-sigma space
    integer(ik),pointer :: ilevel(:)=>null()      ! level index
  end type contract_solT

  type hyperfine_setup_T
    real(rk) :: I1 = -1.0_rk
    real(rk) :: I2 = -1.0_rk
    real(rk) :: fit_bound_ratio
    character(cl) :: fit_optimization_algorithm
  end type hyperfine_setup_T
  !
  integer, parameter :: trk        = selected_real_kind(12)
  integer,parameter  :: jlist_max = 500
  integer,parameter  :: states_max = 50
  type(fieldT),pointer :: poten(:)=>null(),spinorbit(:)=>null(),l2(:)=>null(),lxly(:)=>null(),abinitio(:)=>null(),&
                          dipoletm(:)=>null(),spinspin(:)=>null(),spinspino(:)=>null(),bobrot(:)=>null(),spinrot(:)=>null(),&
                          diabatic(:)=>null(),lambdaopq(:)=>null(),lambdap2q(:)=>null(),lambdaq(:)=>null(),nac(:)=>null(),&
                          lambdam(:)=>null(),lambdan(:)=>null(),spinorbit_eta(:)=>null(),spinspin_theta(:)=>null()
  type(fieldT),pointer :: brot(:)=>null(),quadrupoletm(:)=>null(),magnetictm(:)=>null(),bobvib(:)=>null(),magnetrot(:)=>null()
  !
  ! Fields in the Omega representation
  !
  integer(ik) :: Nspins,NLplus_omega,NSplus_omega,NSR_omega,NBob_omega,Nomegas,Np2q_omega,Nq_omega,NBRot_omega,NNAC_omega
  integer(ik) :: NDiab_omega,NDipole_omega
  type(Omega_gridT),allocatable :: omega_grid(:)
  integer(ik),allocatable :: iLplus_omega(:,:,:,:),iSplus_omega(:,:,:,:),iSR_omega(:,:,:,:),iBOB_omega(:,:,:)
  integer(ik),allocatable :: iP2Q_omega(:,:,:,:),iQ_omega(:,:,:,:),iKin_omega(:,:,:),iBRot_omega(:,:,:),iNAC_omega(:,:,:),&
                             iDiab_omega(:,:,:),iDipole_omega(:,:,:,:)
                             !
  integer(ik),allocatable :: NSplus_omega_each(:,:)
  !
  type(fieldT),pointer :: l_omega_obj(:)=>null(),s_omega_obj(:)=>null(),sr_omega_obj(:)=>null(),bob_omega_obj(:)=>null()
  type(fieldT),pointer :: p2q_omega_obj(:)=>null(),q_omega_obj(:)=>null(),brot_omega_obj(:)=>null()
  type(fieldT),pointer :: nac_omega_obj(:)=>null(),Diab_omega_obj(:)=>null(),Dipole_omega_obj(:)=>null()
  !
  type(fieldT),pointer :: l_omega_tot(:,:,:,:)=>null(),s_omega_tot(:,:,:,:)=>null(),sr_omega_tot(:,:,:,:)=>null(),bob_omega_tot(:,:,:)=>null()
  type(fieldT),pointer :: p2q_omega_tot(:,:,:,:)=>null(),q_omega_tot(:,:,:,:)=>null(),brot_omega_tot(:,:,:)=>null()
  type(fieldT),pointer :: Dipole_omega_tot(:,:,:,:)=>null(),NAC_omega_tot(:,:,:)=>null(),Diab_omega_tot(:,:,:)=>null()
  !
  type(jobT)   :: job
  type(gridT)  :: grid
  type(quantaT),allocatable :: quanta(:)
  integer(ik),allocatable   :: iquanta2ilevel(:,:,:)
  real(rk),allocatable      :: r(:), d2dr(:), r2sc(:),z(:)
  type(actionT)             :: action   ! defines different actions to perform
  type(fittingT)            :: fitting
  type(IntensityT)            :: Intensity
  !type(symmetryT)             :: sym
  !
  integer(ik)   :: nestates=-1,Nspinorbits,Ndipoles,Nlxly,Nl2,Nabi,Ntotalfields=0,Nss,Nsso,Nbobrot,Nsr,Ndiabatic,&
                   Nlambdaopq,Nlambdap2q,Nlambdaq,Nnac,Nbobvib,Nlambdam=0,Nlambdan=0,Nso_eta=0,Nss_theta=0,&
                   vmax,nQuadrupoles,NBrot,nrefstates = 1,&
                   nMagneticDipoles,nMagneticRotDipoles
  real(rk)      :: m1=-1._rk,m2=-1._rk ! impossible, negative initial values for the atom masses
  real(rk)      :: jmin,jmax,amass,hstep,Nspin1=-1.0,Nspin2=-1.0
  real(rk)      :: jmin_global,spin_max,jmax_
  !
  !type(fieldT),pointer :: refined(:)
  type(fieldmapT) :: fieldmap(Nobjects)
  type(eigenT),allocatable :: eigen(:,:)
  !
  type(basisT),allocatable :: basis(:)
  !
  logical :: gridvalue_allocated  = .false.
  logical :: fields_allocated  = .false.
  real(rk),parameter :: enermax = safe_max  ! largest energy allowed

  real(rk), allocatable :: vibrational_contrfunc(:,:)
  integer(ik) :: vibrational_Nchannels = 1  ! number of channel components of each function in vibrational_contrfunc
  !                                           (>1 only for the coupled Omega basis set, CONTRACTION OMEGA COUPLED)
  type(quantaT), allocatable :: vibrational_quantum_number(:)
  integer(ik) :: vibrational_totalroots
  type(hyperfine_setup_T) :: hyperfine_setup
  integer(ik) :: hyperfine_case = 0
  integer(ik), parameter :: GLOBAL_NUM_HFCC_OBJECT = 8
  integer(ik), parameter :: GLOBAL_NUM_HFCC12_OBJECT = 2
  type(FieldListT), target :: hfcc1(GLOBAL_NUM_HFCC_OBJECT)
  type(FieldListT), target :: hfcc2(GLOBAL_NUM_HFCC_OBJECT)
  type(FieldListT), target :: hfcc12(GLOBAL_NUM_HFCC12_OBJECT)
  !
  real(rk),allocatable :: overlap_matelem(:,:)
  !
  public ReadInput,poten,spinorbit,l2,lxly,abinitio,brot,map_fields_onto_grid,fitting,&
    jmin,jmax,vmax,fieldmap,Intensity,eigen,basis,Ndipoles,dipoletm,linkT,rangeT,three_j,quadrupoletm,&
    magnetictm,magnetrot,l_omega_obj,s_omega_obj,sr_omega_obj,brot_omega_obj,p2q_omega_obj,q_omega_obj,&
    nac_omega_obj,overlap_matelem,Diab_omega_obj,Dipole_omega_obj, setup_factorials_lookup,&
    check_point_eigenfunc,check_point_dipoles,check_point_basis_set,compute_vib_integrals
  !
  save grid, Intensity, fitting, action, job, gridvalue_allocated, fields_allocated, hfcc1, hfcc2, hfcc12
  !
contains
  !
  subroutine ReadInput
    !
    use  input
    !
    integer(ik)  :: iobject(Nobjects)
    integer(ik)  :: ipot=0,iso=0,ncouples=0,ilxly=0,iabi=0,idip=0,isr=0,idiab=0,iquad=0,imagnetic=0,imagnetrot=0
    integer(ik)  :: Nparam,alloc,iparam,i,j,iobs,i_t,iref,jref,istate,jstate,istate_,jstate_,item_,ibraket,iabi_,&
                    iobj,iclass_,ielement,nstate_listed
    integer(ik)  :: Nparam_check    !number of parameters as determined automatically by duo (Nparam is specified in input).
    logical      :: zNparam_defined ! true if Nparam is in the input, false otherwise..
    integer(ik)  :: itau,lambda_,x_lz_y_,iobject_,inac,ibobrot
    logical      :: integer_spin = .false., matchfound
    real(rk)     :: unit_field = 1.0_rk,unit_adjust = 1.0_rk, unit_r = 1.0_rk,spin_,jrot2
    real(rk)     :: f_t,jrot,j_list_(1:jlist_max)=-1.0_rk,omega_,sigma_,hstep = -1.0_rk
    real(rk)     :: bound_density
    !
    character(len=cl) :: w,ioname,iTAG,jTAG,States_list(states_max)
    character(len=wl) :: large_fmt
    !
    integer(ik)       :: iut !  iut is a unit number.
    !
    type(fieldT),pointer      :: field,field_
    logical :: eof,include_state,allgrids
    logical :: symmetry_defined=.false.,skip_diabatic,skip_magnetic
    integer :: ic,ierr
    !
    ! -----------------------------------------------------------
    !
    !
    ! read the general input
    ! by Lorenzo Lodi
    ! read everything from std input and write to a temporary (scratch) file.
    !
    write(ioname, '(a, i4)') 'write to a temporary (scratch) file.'
    call IOstart(trim(ioname), iut)
    !
    open(unit=iut, status='scratch', action='readwrite')
    write(large_fmt, '(A,i0,A)') '(A', wl, ')'
    trans_loop: do i=1, max_input_lines
      read(unit=*,fmt=large_fmt,iostat=ierr) line_buffer
      if(ierr /=0) exit trans_loop
      write(iut, '(a)') trim(line_buffer)

      ! This is a hack; I need to know if to echo the input or not before processing it
      ! The option 'do_not_echo_input' is dealt with here as a special case
      line_buffer = adjustl(line_buffer) ! remove leading spaces

      do j=1, len(trim(line_buffer)) ! convert to uppercase
        ic = ichar( line_buffer(j:j))
        if( ic >= 97) line_buffer(j:j) = achar(ic-32)
      enddo

      if( trim(line_buffer) == 'DO_NOT_ECHO_INPUT' ) job%zEchoInput = .false.
    enddo trans_loop
    rewind(iut)

    !
    !
    ! default constants
    !
    jmin = 0 ; jmax = 0
    !
    ! To count objects
    iobject = 0
    !
    nstate_listed = 0
    !
    if( job%zEchoInput) then
      write(out,"('(Transcript of the input --->)')")
      call input_options(echo_lines=.true.,error_flag=1)
    else
      call input_options(echo_lines=.false.,error_flag=1)
    endif

    do
      zNparam_defined = .false. ! For each input block, set number of points/params to undefined
      call read_line(eof,iut) ; if (eof) exit
      call readu(w)
      select case(w)
        !
      case("STOP","FINISH","END")
        !
        exit
        !
      case("") ! do nothing in case of blank lines
        !
      case("PRINT_PECS_AND_COUPLINGS_TO_FILE")
        job%print_pecs_and_couplings_to_file = .true.
        !
      case("PRINT_VIBRATIONAL_ENERGIES_TO_FILE")
        job%print_vibrational_energies_to_file = .true.
        !
      case("PRINT_ROVIBRONIC_ENERGIES_TO_FILE")
        !
        job%print_rovibronic_energies_to_file = .true.
      case("DO_NOT_ECHO_INPUT")
        !
        job%zEchoInput = .false.
      case("DO_NOT_SHIFT_PECS")
        !
        job%zShiftPECsToZero = .false.
      case("DO_NOT_INCLUDE_JS_COUPLING")
        !
        job%zExclude_JS_coupling = .true.
        !
      case("ASSIGN_V_BY_COUNT")
        !
        job%assign_v_by_count = .true.
        !
      case("ASSIGN_V_BY_CONTRIBUTION")
        !
        job%assign_v_by_count = .false.
        !
      case("LEGACY","OLD-VERSION","VERSION")
        !
        job%legacy_version = .true.
        !
        if (item>1) then
          call readi(item_)
          if (item_>2018) job%legacy_version = .false.
        endif
        !
      case ("SOLUTIONMETHOD")
        !
        call readu(w)
        solution_method = trim(w)
        !
      case ("L2CONVENTION")
        !
        call readu(w)
        !
        select case(w)
        case ("SPECIFY_L^2","SPECIFY_L**2" ,"DEFAULT")
          job%diag_L2_fact = 1._rk  !default case
        case ("SPECIFY_LX^2_PLUS_LY^2", "SPECIFY_LX**2_PLUS_LY**2" )
          job%diag_L2_fact = 0._rk  !Lorenzo's choice
        case default
          call report ("Unrecognized L2CONVENTION "//trim(w)// ". " // &
                       "Implemented: DEFAULT, SPECIFY_L**2, SPECIFY_L^2, SPECIFY_LX^2_PLUS_LY^2" // &
                       ", SPECIFY_LX**2_PLUS_LY**2")
        end select
        !
      case ("MEM","MEMORY")
        !
        call readf(memory_limit)
        !
        if (nitems<2) call report("Please specify the memory units",.true.)
        !
        call readu(w)
        !
        select case(w)
          !
        case default
          !
          call report("Unexpected argument in MEMORY",.true.)
          !
        case("TB","T")
          !
          memory_limit = memory_limit*1000.0_rk**2
          !
        case("GB","G")
          !
          memory_limit = memory_limit*1000.0_rk
          !
        case("MB","M")
          !
          memory_limit = memory_limit
          !
        case("KB","K")
          !
          memory_limit = memory_limit/1000.0_rk
          !
        case("B")
          !
          memory_limit = memory_limit/1000.0_rk**2
          !
        end select
        !
      case ("ATOMS") ! chemical symbols of the atoms (possibly with atomic numbers)
        !
        call reada(symbol1)
        call reada(symbol2)
        !
      case ("MASSES","MASS")
        !
        call readf(m1)
        call readf(m2)
        !
      case ("MOLECULE","MOL")
        !
        call readu(w)
        !
        select case(w)
          !
        case ("C2","ALO","X2","XY","CO","CAO","NIH","MGH")
          !
          job%molecule = trim(w)
          !
        case default
          !
          ! write (out,"('  I see this molecule for the first time.')")
          !
          !call report ("Unrecognized unit name "//trim(w)//"implemented: (C2,ALO,X2, XY)",.true.)
          !
        end select
        !
      case('J_LIST','JLIST','JROT','J')
        !
        jmin =  1e6
        jmax = -1.0
        integer_spin = .false.
        i = 0
        do while (item<Nitems.and.i<jlist_max)
          !
          i = i + 1
          !
          call readu(w)
          !
          if (trim(w)/="-") then
            !
            read(w,*) jrot
            !
            j_list_(i) = jrot
            !
          else
            !
            call readf(jrot2)
            !
            do while (item<=Nitems.and.nint(2.0*jrot)<nint(2.0*jrot2))
              !
              jrot = jrot + 1.0
              j_list_(i) = jrot
              i = i + 1
              !
            enddo
            i = i - 1
            !
          endif
          !
          if (i==1.and.mod(nint(2.0_rk*jrot+1.0_rk),2)==1) integer_spin = .true.
          !
          if (i>1.and.mod(nint(2.0_rk*jrot+1.0_rk),2)==0.and.integer_spin) then
            !
            call report("The multiplicities of J-s in J-list/Jrot are inconsistent",.true.)
            !
          endif
          !
          jmin = min(jmin,j_list_(i))
          jmax = max(jmax,j_list_(i))
          !
        enddo
        !
        job%nJ = i
        !
        allocate(job%j_list(i),stat=alloc)
        !
        job%J_list(1:i) = J_list_(1:i)
        !  !
      case ("NSTATES","NESTATES","STATES")
        !
        if (nestates>-1) then
          !
          call report("Conflicting input: Nstates and States cannot be used at the same time: ",.true.)
          !
        endif
        !
        select case (w)
          !
        case ("STATES")
          !
          i = 0
          !
          do while (item<Nitems.and.i<states_max)
            !
            i = i + 1
            call reada(States_list(i))
            !
          enddo
          !
          nestates = i
          !
          nstate_listed = i
          !
        case default
          !
          call readi(nestates)
          !
        end select
        !
        if (nestates<1) call report("nestates cannot be 0 or negative",.true.)
        !
        ! the maximum number of couplings possible, assuming each state may be doubly degenerate
        ! (including diagonal + off-diagonal second-order NAC terms)
        !
        ncouples = 2*nestates*(2*nestates+1)/2
        !
        ! allocate all fields representing the hamiltonian: PEC, spin-orbit, L2, LxLy etc.
        !
        allocate(poten(nestates),spinorbit(ncouples),l2(ncouples),lxly(ncouples),spinspin(ncouples),spinspino(ncouples), &
                 bobrot(nestates),spinrot(nestates),job%vibmax(nestates),job%vibenermax(nestates),diabatic(ncouples),&
                 lambdaopq(nestates),lambdap2q(nestates),lambdaq(nestates),nac(ncouples),bobvib(nestates),&
                 lambdam(nestates),lambdan(nestates),spinorbit_eta(nestates),spinspin_theta(nestates),&
                 quadrupoletm(ncouples),magnetictm(ncouples),magnetrot(nestates),stat=alloc)

        do i = 1, GLOBAL_NUM_HFCC_OBJECT
          allocate(hfcc1(i)%field(nestates), stat=alloc)
          allocate(hfcc2(i)%field(nestates), stat=alloc)
        end do
        do i = 1, GLOBAL_NUM_HFCC12_OBJECT
          allocate(hfcc12(i)%field(nestates), stat=alloc)
        end do
        !
        ! initializing the fields
        !
        job%vibmax = 1e8
        job%vibenermax = enermax
        !
        allocate(abinitio(nestates*Nobjects+5*ncouples),stat=alloc)
        !
        ! This object is need for bound/unbound selection based on <r> 
        allocate(intensity%threshold%bound_rmax(nestates))
        allocate(intensity%threshold%bound_density(nestates))
        allocate(intensity%threshold%bound_aver_density(nestates))
        intensity%threshold%bound_density = sqrt(small_)
        intensity%threshold%bound_aver_density = sqrt(small_)
        !
      case ("NREFSTATES")
        !
        call readi(nrefstates)
        !
        if (nrefstates>nestates) call report("nrefstates cannot be larger than nestates",.true.)
        !
      case ("GRID")
        !
        call read_line(eof,iut) ; if (eof) exit
        call readu(w)
        !
        do while (trim(w)/="".and.trim(w)/="END")
          !
          select case(w)
            !
          case ("NPOINTS")
            !
            call readi(grid%npoints)
            !
          case ("STEP")
            !
            call readf(hstep)
            !
          case ("NSUB","TYPE")
            !
            call readi(grid%nsub)
            !
          case ("RE","REF")
            !
            call readf(grid%re)
            !
          case ("ALPHA")
            !
            call readf(grid%alpha)
            !
          case("RANGE")
            !
            call readf(grid%rmin)
            call readf(grid%rmax)
            !
          case default
            !
            call report ("Unrecognized keyword in GRID: "//trim(w),.true.)
            !
          end select
          !
          if (hstep>0.and.grid%npoints/=0) then
            write(out,"('Illegal grid-input: npoints and step should not appear together')")
            stop "Illegal grid-input: npoints and step should not appear together"
          endif
          !
          if (hstep>0) then
            grid%npoints = (grid%rmax - grid%rmin)/hstep+1
          endif
          !
          call read_line(eof,iut) ; if (eof) exit
          call readu(w)
          !
        enddo
        !
        if (trim(w)/="".and.trim(w)/="END") then
          !
          call report ("Unrecognized keyword in GRID: "//trim(w),.true.)
          !
        endif
        !
      case ("CONTRACTION","VIBRATIONS","VIBRATIONALBASIS")
        !
        call read_line(eof,iut) ; if (eof) exit
        call readu(w)
        !
        do while (trim(w)/="".and.trim(w)/="END")
          !
          select case(w)
            !
          case("VIB","ROT","OMEGA","LAMBDA-SIGMA","LAMBDA-S")
            !
            job%contraction = trim(w)
            !
            if (trim(job%contraction)=="LAMBDA-SIGMA") job%contraction='VIB'
            !
            ! OMEGA COUPLED or OMEGA UNCOUPLED (default): the J=0 vibrational basis set for the Omega representation
            ! is obtained from the coupled-channel problem for each Omega (including the NACs and DBOC) or from the
            ! single-channel problems for each Omega-state (NACs and DBOC are then included in the rovibronic matrix)
            !
            if (trim(job%contraction)=="OMEGA".and.Nitems>1) then
              !
              call readu(w)
              !
              select case (trim(w))
              case ("COUPLED")
                job%omega_coupled = .true.
              case ("UNCOUPLED")
                job%omega_coupled = .false.
              case default
                write(out,"('Input error: illegal OMEGA option in CONTRACTION ',a,', use COUPLED or UNCOUPLED')") trim(w)
                stop 'Input error: illegal OMEGA option in CONTRACTION'
              end select
              !
            endif
            !
          case("COUPLED","UNCOUPLED")
            !
            ! Omega contraction: the J=0 vibrational basis set from the coupled-channel (COUPLED) or single-channel
            ! (UNCOUPLED, default) problems for each Omega, same as OMEGA COUPLED/UNCOUPLED
            !
            job%omega_coupled = (trim(w)=="COUPLED")
            !
          case("DERIVATIVES","DERIVATIVE","NAC-DERIVATIVES")
            !
            ! Omega contraction: method for the r-derivatives of the Omega-transformation (NACs)
            !
            call readu(w)
            !
            select case (trim(w))
            case ("FD","FINITE-DIFFERENCES","FINITE-DIFFERENCE")
              job%omega_derivatives = 'FD'
            case ("SPECTRAL","LOBATTO")
              job%omega_derivatives = 'SPECTRAL'
            case default
              write(out,"('Input error: illegal DERIVATIVES option in CONTRACTION ',a,', use FD or SPECTRAL')") trim(w)
              stop 'Input error: illegal DERIVATIVES option in CONTRACTION'
            end select
            !
          case ("VMAX","VIBMAX","NMAX")
            !
            vmax = 1
            !
            if (Nitems<2) job%vibmax = grid%npoints-1
            !
            ! in some cases (omega) we will need more entries than nestates
            if (Nestates<Nitems-1) then 
              deallocate(job%vibmax)
              allocate(job%vibmax(Nitems-1),stat=alloc)
            endif
            !
            do i = 1,min(Nitems-1,size(job%vibmax))
              call readi(job%vibmax(i))
              job%vibmax(i+1:) = job%vibmax(i)
              vmax = max(vmax,job%vibmax(i))
            enddo
            !
          case("ENERMAX")
            !
            ! in some cases (omega) we will need more entries than nestates
            if (Nestates<Nitems-1) then 
              deallocate(job%vibenermax)
              allocate(job%vibenermax(Nitems-1),stat=alloc)
            endif
            !
            do i = 1,min(Nitems-1,size(job%vibenermax))
              call readf(job%vibenermax(i))
              job%vibenermax(i+1:) = job%vibenermax(i)
            enddo
            !
          case ("STATES")
            !
            call readu(w)
            !
            if (nstate_listed==0) then 
               write(out,"('Input Error: STATES VMAX in CONTRACTION STATES cannot be used with the NSTATES option.')")
               call report ("Use vmax or define individual STATES to process",.true.)
            endif
            !
            do while (trim(w)/="".and.trim(w)/="END")
              !
              select case(w)
                !
              case ("VMAX","VIBMAX","NMAX")
                !
                do while (item<Nitems)
                  !
                  call reada(w)
                  !
                  loop_i_Nstates : do i = 1,nstate_listed
                    !
                    if (trim(w)==trim(states_list(i))) then 
                      !
                      call readi(job%vibmax(i))
                      exit loop_i_Nstates
                      !  
                    endif 
                    !
                  enddo loop_i_Nstates
                  !
                enddo
                !
                ! check if all states have vmax defined 
                do i = 1,Nestates
                  if (job%vibmax(i)>1e7) then 
                    write(out,"('input error contraction states: vmax for ',a,' is undefined')") trim(states_list(i))
                    call report ("input error CONTRACTION STATES: vmax is undefined for at least one state ",.true.)
                  endif 
                enddo 
                !
                call read_line(eof,iut) ; if (eof) exit
                call readu(w)
                !
              case default
                !
                call report ("Unrecognized keyword in CONTRACTION STATES: "//trim(w),.true.)
                !
              end select 
              !
            enddo
            !
          case default
            !
            call report ("Unrecognized keyword in CONTRACTION: "//trim(w),.true.)
            !
          end select
          !
          call read_line(eof,iut) ; if (eof) exit
          call readu(w)
          !
        enddo
        !
        if (trim(w)/="".and.trim(w)/="END") then
          !
          write (out,"('input: wrong last line in CONTRACTION =',a)") trim(w)
          stop 'input - illegal last line in CONTRACTION'
          !
        endif
        !
        if (job%omega_coupled.and.trim(job%contraction)/="OMEGA") then
          !
          write (out,"('input error: COUPLED in CONTRACTION can be used only with the OMEGA contraction')")
          stop 'input error: COUPLED in CONTRACTION can be used only with the OMEGA contraction'
          !
        endif
        !
      case("CHECK_POINT","CHECKPOINT","CHECKPOINTS")
        !
        ! skip if checkpoint NONE
        if (Nitems>1) then
          call readu(w)
          if (trim(w)=="NONE".or.trim(w)=="OFF") then
            do while (trim(w)/="".and.trim(w)/="END")
              call read_line(eof,iut) ; if (eof) exit
              call readu(w)
            enddo
            cycle
          endif
        endif
        !
        call read_line(eof,iut) ; if (eof) exit
        call readu(w)
        !
        do while (trim(w)/="".and.trim(w)/="END")
          !
          select case(w)
            !
          case('EIGENFUNC','EIGENVECT','EIGENVECTORS')
            !
            !job%eigenfile%vectors  = 'eigen'
            !
            call readu(w)
            !
            job%IO_eigen = trim(w)
            !
            if (all(trim(w)/=(/'READ','SAVE','NONE'/))) then
              call report('ReadInput: illegal key in CHECK_POINT '//trim(w),.true.)
            endif
            !
            if (Nitems>2) then 
              !
              call readu(w)
              !
              select case(trim(w))
              case('ASCII')
                job%IO_eigen_ascii = .true.
              case('BIN')
                job%IO_eigen_ascii = .false.
              case default
                call report('ReadInput: illegal key in eigenfunc save'//trim(w),.true.)
              end select            
              !
            endif
            !
          case('DENSITY','DENS')
            !
            call readu(w)
            !
            job%IO_density = trim(w)
            !job%IO_eigen = 'SAVE'
            job%basis_set='KEEP'
            !
            if (all(trim(w)/=(/'READ','SAVE','NONE'/))) then
              call report('ReadInput: illegal key in CHECK_POINT '//trim(w),.true.)
            endif
            !
          case('VECTOR-FILENAME','VECTOR','FILENAME','NAME','FILE')
            !
            call reada(w)
            !
            job%eigenfile%vectors = trim(w)
            !
          case('BASIS_SET','BASIS-SET')
            !
            call readu(w)
            !
            if (all(trim(w)/=(/'KEEP','NONE'/))) then
              call report('ReadInput: illegal key in CHECK_POINT /= KEEP or NONE '//trim(w),.true.)
            endif
            !
            job%basis_set  = trim(w)
            !
          case('TM','DIPOLE')
            !
            call readu(w)
            !
            if (all(trim(w)/=(/'READ','SAVE','NONE','CALC'/))) then
              call report('ReadInput: illegal key in CHECK_POINT '//trim(w),.true.)
            endif
            !
            job%IO_dipole = trim(w)
            !
          case default
            !
            call report('ReadInput: illegal key in CHECK_POINT '//trim(w),.true.)
            !
          end select
          !
          call read_line(eof,iut) ; if (eof) exit
          call readu(w)
          !
        enddo
        !
        if (trim(w)/="".and.trim(w)/="END") then
          call report('ReadInput: wrong last line in CHECK_POINTS ='//trim(w),.true.)
        endif
        !
      case ("DIAGONALIZER","EIGENSOLVER","FINALSTATES")
        !
        call read_line(eof,iut) ; if (eof) exit
        call readu(w)
        !
        do while (trim(w)/="".and.trim(w)/="END")
          !
          select case(w)
            !
          case('SYEV','SYEVR')
            !
            job%diagonalizer = trim(w)
            !
          case ("GAMMA")
            !
            i = 1
            job%select_gamma = .false.
            call readi(i_t)
            !
            do while (i_t/=0.and.i<=size(job%select_gamma))
              !
              i = i+1
              !
              job%select_gamma(i_t) = .true.
              !
              call readi(i_t)
              !
            enddo
            !
          case("NROOTS")
            !
            !call readi(job%nroots)
            !
            if (nitems-1==1) then
              !
              call readi(i)
              job%nroots(:) = i
              !
            else
              !
              if (nitems-1>20) then
                !
                write (out,"('input: too many entries in roots (>20): ',i8)") nitems-1
                stop 'input - illigal number of entries in nroots'
                !
              endif
              !
              do i =1,nitems-1
                !
                call readi(job%nroots(i))
                !
              end do
              !
            endif
            !
          case("MAXITER")
            !
            call readi(job%maxiter)
            !
          case("CONTRACTION")
            !
            call readu(job%contraction)
            !
          case("TOLERANCE","TOL")
            !
            call readf(job%tolerance)
            !
          case("UPLIMIT","ENERMAX","ENERCUT")
            !
            call readf(job%upper_ener)
            !
          case("THRESHOLD","THRESH")
            !
            call readf(job%thresh)
            !
          case("ZPE")
            !
            call readf(job%zpe)
            job%shift_to_zpe = .false.
            !
          case default
            !
            call report ("Unrecognized keyword in DIAGONALIZER: "//trim(w),.true.)
            !
          end select
          !
          call read_line(eof,iut) ; if (eof) exit
          call readu(w)
          !
        enddo
        !
        if (trim(w)/="".and.trim(w)/="END") then
          !
          write (out,"('input: wrong last line in DIAGONALIZER =',a)") trim(w)
          stop 'input - illigal last line in DIAGONALIZER'
          !
        endif
        !
      case("HYPERFINE")
        ! skip if hyperfine NONE
        if (Nitems>1) then
          call readu(w)
          if (trim(w)=="NONE".or.trim(w)=="OFF") then
            action%hyperfine = .false.
            do while (trim(w)/="".and.trim(w)/="END")
              call read_line(eof,iut) ; if (eof) exit
              call readu(w)
            enddo
            cycle
          endif
        endif
        !
        action%save_eigen_J = .true.
        action%hyperfine = .True.
        !
        job%basis_set = 'KEEP'
        !
        call read_line(eof,iut) ; if (eof) exit
        call readu(w)
        do while (trim(w)/="".and.trim(w)/="END")
          select case(w)
          case("I")
            if (nitems<2.or.nitems>3) call report("HYPERFINE: Please only enter one or two spin values.")
            call read_spin(hyperfine_setup%I1)
            if (nitems > 2) call read_spin(hyperfine_setup%I2)
          case("I1")
            if (nitems/=2) call report("HYPERFINE: Please only enter one spin value.")
            call read_spin(hyperfine_setup%I1)
          case("I2")
            if (nitems/=2) call report("HYPERFINE: Please only enter one spin value.")
            call read_spin(hyperfine_setup%I2)
          case default
            call report ("Unrecognized hyperfine keyword: "//trim(w),.true.)
          end select

          call read_line(eof,iut) ; if (eof) exit
          call readu(w)
        end do
        !
      case("FITTING")
        !
        action%fitting = .true.
        !
        ! skip if fitting NONE
        if (Nitems>1) then
          call readu(w)
          if (trim(w)=="NONE".or.trim(w)=="OFF") then
            action%fitting = .false.
            do while (trim(w)/="".and.trim(w)/="END")
              call read_line(eof,iut) ; if (eof) exit
              call readu(w)
            enddo
            cycle
          endif
        endif
        !
        call read_line(eof,iut) ; if (eof) exit
        call readu(w)
        !
        do while (trim(w)/="".and.trim(w)/="END")
          !
          select case(w)
            !
          case('J_LIST','JLIST','J','JROT')
            !
            i = 0
            !do while (item<Nitems.and.i<jlist_max)
            !   !
            !   i = i + 1
            !   !
            !   call readf(j_list_(i))
            !   !
            !enddo
            !
            do while (item<Nitems.and.i<jlist_max)
              !
              i = i + 1
              !
              call readu(w)
              !
              if (trim(w)/="-") then
                !
                read(w,*) jrot
                !
                j_list_(i) = jrot
                !
              else
                !
                call readf(jrot2)
                !
                do while (item<=Nitems.and.nint(2.0*jrot)<nint(2.0*jrot2))
                  !
                  jrot = jrot + 1.0
                  j_list_(i) = jrot
                  i = i + 1
                  !
                enddo
                !
                i = i - 1
                !
              endif
              !
            enddo
            !
            fitting%nJ = i
            allocate(fitting%j_list(i),stat=alloc)
            fitting%J_list(1:i) = J_list_(1:i)
            !
          case('ITMAX','ITERMAX','ITER')
            !
            call readi(fitting%itermax)
            !
          case('ROBUST')
            !
            call readf(fitting%robust)
            !
          case('TARGET_RMS')
            !
            call readf(fitting%target_rms)
            !
          case('INTENSITY')
            !
            intensity%use_fitting = .true.
            !
          case('FIT_TYPE','FIT-TYPE')
            !
            call readu(fitting%fit_type)
            !
          case('WEIGHTING')
            !
            call readu(fitting%weighting)
            !
            select case (trim(fitting%weighting))
            case ('UNCERTAINTIES','UNCERTAINTY','WEIGHTS','WEIGHT','NONE','DEFAULT')
              continue
            case default
              call report ("Unrecognized WEIGHTING option in FITTING: "//trim(fitting%weighting),.true.)
            end select
            !
          case('THRESH_ASSIGN','THRESH_REASSIGN','THRESH_LOCK','LOCK','LOCK_QUANTA')
            !
            call readf(fitting%threshold_lock)
            !
          case('THRESH_OBS-CALC')
            ! switch off weights for residuals larger than THRESH_OBS-CALC
            !
            call readf(fitting%threshold_obs_calc)
            !
          case('SVD-TOL','SVD_TOL','SVDTOL')
            !
            call readf(fitting%svd_tol)
            !
          case("IPARAM")
            !
            call readi(fitting%iparam(1))
            call readi(fitting%iparam(2))
            !
          case('GEOMETRIES')
            !
            call readl(fitting%geom_file)
            !
          case('OUTPUT')
            !
            call reada(fitting%output_file)
            !
          case('ZPE')
            !
            call readf(fitting%zpe)
            fitting%shift_to_zpe = .false.
            !
          case('FIT_FACTOR')
            !
            call readf(fitting%factor)
            !
          case('FIT_SCALE')
            !
            call readf(fitting%fit_scaling)
            !
          case('LINEAR_SEARCH','LINEAR-SEARCH')
            !
            call readi(fitting%linear_search)
            !
          case('ABINIIO')
            !
            ! ignore the experiment and fit to the ab initio curves only
            !
            fitting%factor = small_
            !
          case('ENER','ENERGIES','FREQ','FREQUENCY','FREQUENCIES','WAVENUMBERS')
            !
            if (w(1:4)=='FREQ'.or.w(1:4)=='WAVE') then
              action%frequency = .true.
            endif
            !
            Nparam_check = 0
            !
            call input_options(echo_lines=.false.)
            !
            do while (trim(w)/="END")
              !
              call read_line(eof,iut) ; if (eof) exit
              !
              call readu(w)
              !
              Nparam_check = Nparam_check+1
              !
            enddo
            !
            Nparam_check = Nparam_check-1
            !
            if( job%zEchoInput) call input_options(echo_lines=.true.)
            !
            if (trim(w) /= "END") then
              call report ("ERROR: Cannot find `END' statement)",.true.)
            endif
            !
            ! go back to beginning of VALUES block and reset `w' to original value
            do i=1, Nparam_check+1
              backspace(unit=iut)
            enddo
            !
            fitting%Nenergies = Nparam_check
            !
            !call readi(fitting%Nenergies)
            !
            allocate (fitting%obs(1:fitting%Nenergies),stat=alloc)
            if (alloc/=0) then
              write (out,"(' Error ',i0,' initializing obs. energy related arrays')") alloc
              stop 'obs. energy arrays - alloc'
            end if
            !
            iobs = 0
            !
            call read_line(eof,iut) ; if (eof) exit
            call readu(w)
            !
            do while (trim(w)/="END".and.iobs<fitting%Nenergies)
              !
              iobs = iobs + 1
              !
              if (.not.action%frequency.and.nitems<9) then
                call report('input: wrong number of records in obs_fitting_energies (maybe using old input' &
                            // ' and need to add omega)',.true.)
              endif
              !
              if (action%frequency.and.nitems<16) then
                call report('input: wrong number of records in obs_fitting_frequency (maybe line is too long ' &
                            // ' (>300) or old input and need to add omega)',.true.)
              endif
              !
              CALL reread(-1)
              !
              call readf(fitting%obs(iobs)%Jrot)
              !
              !read(w,"(f9.1)") fitting%obs(iobs)%Jrot
              !
              ! get the index number of the current Jrot in J_list
              !
              i = 0
              matchfound = .false.
              if (.not.associated(fitting%J_list)) then
                fitting%nJ = 1
                allocate(fitting%j_list(1),stat=alloc)
                fitting%J_list(1) = 0
                if (.not.integer_spin) fitting%J_list(1) = 0.5
              endif
              do while( i<fitting%nJ.and..not.matchfound )
                !
                i = i + 1
                if (fitting%J_list(i)/=fitting%obs(iobs)%Jrot) cycle
                matchfound = .true.
                !
              enddo
              !
              ! skip current line if these Jrot-s are not processed
              if (.not.matchfound) then
                iobs = iobs-1
                call read_line(eof,iut) ; if (eof) exit
                call readu(w)
                cycle
              endif
              !
              fitting%obs(iobs)%irot = i
              !
              ! parity:
              !
              call readu(w)
              !
              select case(w)
                !
              case ('E')
                !
                if ( mod( nint( 2.0*fitting%obs(iobs)%Jrot ),2 )==1 ) then
                  itau = mod( nint( fitting%obs(iobs)%Jrot-0.5 ),2 )
                else
                  itau = mod( nint( fitting%obs(iobs)%Jrot ),2 )
                endif
                !
              case ('F')
                !
                if ( mod( nint( 2.0*fitting%obs(iobs)%Jrot ),2 )==1 ) then
                  itau = mod( nint( fitting%obs(iobs)%Jrot-0.5 )+1,2 )
                else
                  itau = mod( nint( fitting%obs(iobs)%Jrot )+1,2 )
                endif
                !
              case ('+','+1','1')
                !
                itau = 0
                !
              case ('-','-1')
                !
                itau = 1
                !
              case default
                !
                read(w,"(i2)") itau
                !
              end select
              !
              fitting%obs(iobs)%iparity = itau
              !
              call readi(fitting%obs(iobs)%N)
              !
              if (action%frequency) then
                call readf(fitting%obs(iobs)%Jrot_)
                !
                i = 0
                matchfound = .false.
                do while( i<fitting%nJ.and..not.matchfound )
                  !
                  i = i + 1
                  if (fitting%J_list(i)/=fitting%obs(iobs)%Jrot_) cycle
                  matchfound = .true.
                  !
                enddo
                !
                ! skip current line if these Jrot-s are not processed
                if (.not.matchfound) then
                  iobs = iobs-1
                  call read_line(eof,iut) ; if (eof) exit
                  call readu(w)
                  cycle
                endif
                !
                fitting%obs(iobs)%irot_ = i
                !
                ! parity:
                !
                call readu(w)
                !
                select case(w)
                  !
                case ('E')
                  !
                  if ( mod( nint( 2.0*fitting%obs(iobs)%Jrot_ ),2 )==1 ) then
                    itau = mod( nint( fitting%obs(iobs)%Jrot_-0.5 ),2 )
                  else
                    itau = mod( nint( fitting%obs(iobs)%Jrot_ ),2 )
                  endif
                  !
                case ('F')
                  !
                  if ( mod( nint( 2.0*fitting%obs(iobs)%Jrot_ ),2 )==1 ) then
                    itau = mod( nint( fitting%obs(iobs)%Jrot_-0.5 )+1,2 )
                  else
                    itau = mod( nint( fitting%obs(iobs)%Jrot_ )+1,2 )
                  endif
                  !
                case ('+','+1','1')
                  !
                  itau = 0
                  !
                case ('-','-1')
                  !
                  itau = 1
                  !
                case default
                  !
                  read(w,"(i2)") itau
                  !
                end select
                !
                fitting%obs(iobs)%iparity_ = itau
                !
                call readi(fitting%obs(iobs)%N_)
                !
                call readf(fitting%obs(iobs)%energy)
                !
              else
                !
                ! Check if this number has been already used and change it by 1
                !
                call check_unique_obs_energies(iobs)
                call readf(fitting%obs(iobs)%energy)
              endif
              !
              ! read the state label
              call reada(iTAG)
              !
              !call StateStart(iTAG,iref)
              !
              call StateCheck(iTAG,iref)
              !
              fitting%obs(iobs)%quanta%istate = iref
              fitting%obs(iobs)%quanta%iTAG   = iTAG
              !
              !call readi(fitting%obs(iobs)%quanta%istate)
              !
              ! skip current line if this state is not processed
              !
              if (fitting%obs(iobs)%quanta%istate>Nestates.or.iref==0) then
                iobs = iobs-1
                call read_line(eof,iut) ; if (eof) exit
                call readu(w)
                cycle
              endif
              !
              call readi(fitting%obs(iobs)%quanta%v)
              call readi(fitting%obs(iobs)%quanta%ilambda)
              call readf(fitting%obs(iobs)%quanta%sigma)
              !
              if (.not.action%frequency.and.nitems==9) then
                ! old input where omega was not present
                !
                fitting%obs(iobs)%quanta%omega = fitting%obs(iobs)%quanta%sigma + real(fitting%obs(iobs)%quanta%ilambda,rk)
                !
              else
                !
                call readf(fitting%obs(iobs)%quanta%omega)
                !
              endif
              !
              fitting%obs(iobs)%quanta%spin = poten(fitting%obs(iobs)%quanta%istate)%spini
              !
              if (action%frequency) then
                !
                ! read the state label
                call reada(iTAG)
                !
                !call StateStart(iTAG,iref)
                call StateCheck(iTAG,iref)
                !
                fitting%obs(iobs)%quanta_%istate = iref
                fitting%obs(iobs)%quanta_%iTAG   = iTAG
                !
                !call readi(fitting%obs(iobs)%quanta_%istate)
                !
                ! skip current line if this state is not processed
                !
                if (fitting%obs(iobs)%quanta_%istate>Nestates.or.iref==0) then
                  iobs = iobs-1
                  call read_line(eof,iut) ; if (eof) exit
                  call readu(w)
                  cycle
                endif
                !
                call readi(fitting%obs(iobs)%quanta_%v)
                call readi(fitting%obs(iobs)%quanta_%ilambda)
                call readf(fitting%obs(iobs)%quanta_%sigma)
                call readf(fitting%obs(iobs)%quanta_%omega)
                !
                fitting%obs(iobs)%quanta_%spin = poten(fitting%obs(iobs)%quanta_%istate)%spini
                !
                !fitting%obs(iobs)%quanta_%omega = fitting%obs(iobs)%quanta_%sigma + real(fitting%obs(iobs)%quanta_%ilambda,rk)
                !
              endif
              !
              if (fitting%obs(iobs)%quanta%istate>Nestates.or.fitting%obs(iobs)%quanta%istate<1) then
                call report('input: illegal state',.true.)
              endif
              !
              !call readf(fitting%obs(i)%quanta%omega)
              !
              !if (abs(fitting%obs(i)%quanta%sigma)>fitting%obs(i)%quanta%spin) then
              !   call report('input: sigma is large than spin',.true.)
              !endif
              !
              call readf(fitting%obs(iobs)%weight)
              !
              !if (fitting%obs(iobs)%Jrot<jmin.or.fitting%obs(iobs)%Jrot>jmax.or.&
              !   (action%frequency.and.fitting%obs(iobs)%Jrot_<jmin.or.fitting%obs(iobs)%Jrot_>jmax) ) then
              !    iobs = iobs-1
              !endif
              !
              call read_line(eof,iut) ; if (eof) exit
              call readu(w)
              !
            enddo
            !
          case default
            !
            call report ("Unrecognized keyword name (error 01): "//trim(w),.true.)
            !
          end select
          !
          call read_line(eof,iut) ; if (eof) exit
          call readu(w)
          !
        enddo
        !
        fitting%Nenergies = iobs
        !
        if (associated(fitting%obs)) then
          select case (trim(fitting%weighting))
          case ('UNCERTAINTIES','UNCERTAINTY')
            do iobs = 1, fitting%Nenergies
              if (fitting%obs(iobs)%weight > small_) then
                fitting%obs(iobs)%weight = 1.0_rk / fitting%obs(iobs)%weight
              else
                fitting%obs(iobs)%weight = 0.0_rk
              endif
            enddo
          end select
        endif
        !
        if (trim(w)/="".and.trim(w)/="END") then
          call report ('wrong last line in FITTING ',.false.)
        endif
        !
      case("SPIN-ORBIT","SPIN-ORBIT-X","SPIN-ORBIT-Z","POTEN","POTENTIAL","L2","L**2","LXLY","LYLX","ABINITIO",&
           "LPLUS","L+","L_+","LX","DIPOLE","TM","DIPOLE-MOMENT","DIPOLE-X",&
           "SPIN-SPIN","SPIN-SPIN-O","BOBROT","BOB-ROT","BETA","SPIN-ROT","SPIN-ROTATION","DIABATIC","DIABAT",&
           "LAMBDA-OPQ","LAMBDA-P2Q","LAMBDA-Q","LAMBDAOPQ","LAMBDAP2Q","LAMBDAQ","NAC","BOBVIB","ALPHA",&
           "LAMBDA-O","LAMBDAO","LAMBDA-P","LAMBDAP","LAMBDA-P4Q","LAMBDAP4Q",&
           "LAMBDA-M","LAMBDAM","LAMBDA-MNOPQ","LAMBDAMNOPQ","LAMBDA-N","LAMBDAN","LAMBDA-NOPQ","LAMBDANOPQ",&
           "SPIN-ORBIT-ETA","SPINORBIT-ETA","SPIN-ORBIT-3","SPIN-SPIN-THETA","SPINSPIN-THETA","SPIN-SPIN-4",&
           "MAGNETIC","MAGNETIC-X","QUADRUPOLE","MAGNETROT","MAGNETIC-ROT", &
           "HFCC-BF-1", "HFCC-A-1", "HFCC-C-1", "HFCC-D-1", "HFCC-CI-1", "HFCC-CIP-1", "HFCC-EQQ0-1", "HFCC-EQQ2-1", &
           "HFCC-BF-2", "HFCC-A-2", "HFCC-C-2", "HFCC-D-2", "HFCC-CI-2", "HFCC-CIP-2", "HFCC-EQQ0-2", "HFCC-EQQ2-2", &
           "HFCC-BF", "HFCC-A", "HFCC-C", "HFCC-D", "HFCC-CI", "HFCC-CIP", "HFCC-EQQ0", "HFCC-EQQ2", &
           "HFCC-II", "HFCC-II-D", "HFCC-II-DIPOLE", "HFCC-IIS", "HFCC-II-SCALAR")
        !
        ibraket = 0
        !
        ! initializing units
        unit_field = 1 ; unit_r = 1
        !
        select case (w)
          !
        case("POTEN","POTENTIAL")
          !
          iobject(1) = iobject(1) + 1
          !
          call reada(w)
          !
          include_state = .true.
          if (nstate_listed>0) include_state = .false.
          loop_istate_pot : do istate=1,nstate_listed
            if (trim(w)==trim(States_list(istate))) then
              include_state = .true.
              !
              exit loop_istate_pot
            endif
          enddo loop_istate_pot
          !
          if (.not.include_state.or.iobject(1)>nestates) then
            !print "(a,i4,a,i6)","The state # ",iobject(1)," is not included for the total number of states",nestates
            !call report ("Too many potentials given in the input",.true.)
            !
            iobject(1) = iobject(1) - 1
            !
            do while (trim(w)/="".and.trim(w)/="END")
              call read_line(eof,iut) ; if (eof) exit
              call readu(w)
            enddo
            !
            cycle
          endif
          !
          ipot = iobject(1)
          !
          field => poten(iobject(1))
          field%istate = iobject(1)
          field%jstate = iobject(1)
          !
          field%iTAG = w
          !
          !call reada(field%iTAG)
          !
          field%jTAG = field%iTAG
          !
          ! Map the state TAG to an integer count
          !
          call StateStart(field%iTAG,field%iref)
          !
          !call readi(field%iref)
          field%jref = field%iref
          field%class = "POTEN"
          !
          ! Check if it was defined before
          do istate=1,iobject(1)-1
            if (field%iref==poten(istate)%iref) then
              call report ("poten object is repeated",.true.)
            endif
          enddo
          !
          if (action%fitting) call report ("POTEN cannot appear after FITTING",.true.)
          !
        case("DIPOLE","TM","DIPOLE-MOMENT","DIPOLE-X")
          !
          if (idip==0) then
            allocate(dipoletm(ncouples),stat=alloc)
          endif
          !
          call input_non_diagonal_field(Nobjects,Nobjects,iobject(Nobjects),dipoletm,ierr)
          !
          if (ierr>0) cycle
          !
          field => dipoletm(iobject(Nobjects))
          !
          idip = iobject(Nobjects)
          !
          if (idip>ncouples) then
            write(out, "(2a,i4,a,i6)") trim(w),": Number of couplings = ",iso," exceeds the maximal allowed value",ncouples
            call report ("Too many couplings given in the input for"//trim(w),.true.)
          endif
          !
          if (trim(w)=='DIPOLE-X') then
            field%molpro = .true.
          endif
          !
        case("SPIN-ORBIT","SPIN-ORBIT-X","SPIN-ORBIT-Z")
          !
          call input_non_diagonal_field(Nobjects,2,iobject(2),spinorbit,ierr)
          !
          if (ierr>0) cycle
          !
          field => spinorbit(iobject(2))
          !
          iso = iobject(2)
          !
          if (iso>ncouples) then
            write(out, "(2a,i4,a,i6)") trim(w),": Number of couplings = ",iso," exceeds the maximal allowed value",ncouples
            call report ("Too many couplings given in the input for"//trim(w),.true.)
          endif
          !
          if (trim(w)=='SPIN-ORBIT-X'.or.trim(w)=='SPIN-ORBIT-Z') then
            field%molpro = .true.
          endif
          !
        case("LXLY","LYLX","L+","L_+","LX")
          !
          call input_non_diagonal_field(Nobjects,4,iobject(4),lxly,ierr)
          !
          if (ierr>0) cycle
          !
          field => lxly(iobject(4))
          !
          ilxly = iobject(4)
          !
          if (ilxly>ncouples) then
            print "(2a,i4,a,i6)",trim(w),": Number of L+ couplings = ",ilxly," exceeds the maximal allowed value",ncouples
            call report ("Too many L+ couplings given in the input for"//trim(w),.true.)
          endif
          !
          !call set_field_refs(field,iref,jref,istate_,jstate_)
          !field%class = "L+"
          !
          if (trim(w)=='LX') then
            field%molpro = .true.
          endif
          !
        case("L2","L**2", "L^2")
          !
          call input_non_diagonal_field(Nobjects,3,iobject(3),l2,ierr)
          !
          if (ierr>0) cycle
          !
          field => l2(iobject(3))
          !
        case("BOB-ROT","BOBROT","ALPHA")
          !
          call input_non_diagonal_field(Nobjects,7,iobject(7),bobrot,ierr)
          !
          if (ierr>0) cycle
          !
          field => bobrot(iobject(7))
          !
        case("SPIN-SPIN")
          !
          call input_non_diagonal_field(Nobjects,5,iobject(5),spinspin,ierr)
          !
          if (ierr>0) cycle
          !
          field => spinspin(iobject(5))
          !
          ! non-diagonal spin-spin term
          !
        case("SPIN-SPIN-O")
          !
          call input_non_diagonal_field(Nobjects,6,iobject(6),spinspino,ierr)
          !
          if (ierr>0) cycle
          !
          field => spinspino(iobject(6))
          !
        case("SPIN-ROT","SPIN-ROTATION")
          !
          ! spin-rotation (gammma) term
          !
          call input_non_diagonal_field(Nobjects,8,iobject(8),spinrot,ierr)
          !
          if (ierr>0) cycle
          !
          field => spinrot(iobject(8))
          !
          isr = iobject(8)
          !
        case("DIABAT","DIABATIC")
          !
          call input_non_diagonal_field(Nobjects,9,iobject(9),diabatic,ierr)
          !
          if (ierr>0) cycle
          !
          field => diabatic(iobject(9))
          !
          idiab = iobject(9)
          !
        case("LAMBDA-OPQ","LAMBDAOPQ","LAMBDA-O","LAMBDAO")  ! o+p+q (Pi) or o+3p+6q (Delta)
          !
          call input_non_diagonal_field(Nobjects,10,iobject(10),lambdaopq,ierr)
          !
          if (ierr>0) cycle
          !
          field => lambdaopq(iobject(10))
          !
          ! -(p+2q) (Pi) or -(p+4q) (Delta)
          !
        case("LAMBDA-P2Q","LAMBDAP2Q","LAMBDA-P","LAMBDAP","LAMBDA-P4Q","LAMBDAP4Q")
          !
          call input_non_diagonal_field(Nobjects,11,iobject(11),lambdap2q,ierr)
          !
          if (ierr>0) cycle
          !
          field => lambdap2q(iobject(11))
          !
        case("LAMBDA-Q","LAMBDAQ")
          !
          call input_non_diagonal_field(Nobjects,12,iobject(12),lambdaq,ierr)
          !
          if (ierr>0) cycle
          !
          field => lambdaq(iobject(12))
          !
        case("NAC")
          !
          call input_non_diagonal_field(Nobjects,13,iobject(13),nac,ierr)
          !
          if (ierr>0) cycle
          !
          field => nac(iobject(13))
          !
        case("BOB-VIB","BOBVIB","BETA")
          !
          call input_non_diagonal_field(Nobjects,14,iobject(14),bobvib,ierr)
          !
          if (ierr>0) cycle
          !
          field => bobvib(iobject(14))
          !
        case("LAMBDA-M","LAMBDAM","LAMBDA-MNOPQ","LAMBDAMNOPQ")
          !
          call input_non_diagonal_field(Nobjects,15,iobject(15),lambdam,ierr)
          !
          if (ierr>0) cycle
          !
          field => lambdam(iobject(15))
          !
        case("LAMBDA-N","LAMBDAN","LAMBDA-NOPQ","LAMBDANOPQ")
          !
          call input_non_diagonal_field(Nobjects,16,iobject(16),lambdan,ierr)
          !
          if (ierr>0) cycle
          !
          field => lambdan(iobject(16))
          !
        case("SPIN-ORBIT-ETA","SPINORBIT-ETA","SPIN-ORBIT-3")
          !
          call input_non_diagonal_field(Nobjects,17,iobject(17),spinorbit_eta,ierr)
          !
          if (ierr>0) cycle
          !
          field => spinorbit_eta(iobject(17))
          !
        case("SPIN-SPIN-THETA","SPINSPIN-THETA","SPIN-SPIN-4")
          !
          call input_non_diagonal_field(Nobjects,18,iobject(18),spinspin_theta,ierr)
          !
          if (ierr>0) cycle
          !
          field => spinspin_theta(iobject(18))
          !
        case("QUADRUPOLE")
          !
          if (iquad==0) then
            allocate(quadrupoletm(ncouples),stat=alloc)
          endif
          !
          call input_non_diagonal_field(Nobjects,Nobjects-3,iobject(Nobjects-3),quadrupoletm,ierr)
          !
          if (ierr>0) cycle
          !
          field => quadrupoletm(iobject(Nobjects-3))
          !
          iquad = iobject(Nobjects-3)
          !
          if (iquad>ncouples) then
            write(out, "(2a,i4,a,i6)") trim(w),": Number of couplings = ",iso," exceeds the maximal allowed value",ncouples
            call report ("Too many couplings given in the input for"//trim(w),.true.)
          endif
          !
        case("MAGNETIC","MAGNETIC-DIPOLE","MAGNETIC-X")
          !
          if (imagnetic==0) then
            allocate(magnetictm(ncouples),stat=alloc)
          endif
          !
          call input_non_diagonal_field(Nobjects,Nobjects-4,iobject(Nobjects-4),magnetictm,ierr)
          !
          if (ierr>0) cycle
          !
          field => magnetictm(iobject(Nobjects-4))
          !
          imagnetic = iobject(Nobjects-4)
          !
          if (imagnetic>ncouples) then
            write(out, "(2a,i4,a,i6)") trim(w),": Number of couplings = ",iso," exceeds the maximal allowed value",ncouples
            call report ("Too many couplings given in the input for"//trim(w),.true.)
          endif
          !
          if (trim(w)=='MAGNETIC-X') then
            field%molpro = .true.
          endif
          !
          intensity%tdm = .true.
          !
        case("MAGNETROT","MAGNETIC-ROT","MAGNET-ROT")
          !
          if (imagnetrot==0) then
            allocate(magnetrot(ncouples),stat=alloc)
          endif
          !
          call input_non_diagonal_field(Nobjects,Nobjects-5,iobject(Nobjects-5),magnetrot,ierr)
          !
          if (ierr>0) cycle
          !
          field => magnetrot(iobject(Nobjects-5))
          !
          imagnetrot = iobject(Nobjects-5)
          !
          if (imagnetic>ncouples) then
            write(out, "(2a,i4,a,i6)") trim(w),": Number of couplings = ",iso," exceeds the maximal allowed value",ncouples
            call report ("Too many couplings given in the input for"//trim(w),.true.)
          endif
          !
          if (trim(w)=='MAGNETROT-X') then
            field%molpro = .true.
          endif
          !
          intensity%tdm = .true.
          !
        !! start to read the hyperfine coupling constant/curves (hfcc)
        case("HFCC-BF", "HFCC-BF-1")
          call input_hfcc_field(hfcc1(1), 21, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-A", "HFCC-A-1")
          call input_hfcc_field(hfcc1(2), 22, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-C", "HFCC-C-1")
          call input_hfcc_field(hfcc1(3), 23, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-D", "HFCC-D-1")
          call input_hfcc_field(hfcc1(4), 24, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-CI", "HFCC-CI-1")
          call input_hfcc_field(hfcc1(5), 25, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-CIP", "HFCC-CIP-1")
          call input_hfcc_field(hfcc1(6), 26, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-EQQ0", "HFCC-EQQ0-1")
          call input_hfcc_field(hfcc1(7), 27, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-EQQ2", "HFCC-EQQ2-1")
          call input_hfcc_field(hfcc1(8), 28, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-BF-2")
          call input_hfcc_field(hfcc2(1), 31, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-A-2")
          call input_hfcc_field(hfcc2(2), 32, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-C-2")
          call input_hfcc_field(hfcc2(3), 33, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-D-2")
          call input_hfcc_field(hfcc2(4), 34, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-CI-2")
          call input_hfcc_field(hfcc2(5), 35, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-CIP-2")
          call input_hfcc_field(hfcc2(6), 36, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-EQQ0-2")
          call input_hfcc_field(hfcc2(7), 37, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-EQQ2-2")
          call input_hfcc_field(hfcc2(8), 38, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-II", "HFCC-II-D", "HFCC-II-DIPOLE")
          call input_hfcc_field(hfcc12(1), 41, ierr)
          if (ierr /= 0) cycle
          !!
        case("HFCC-IIS", "HFCC-II-SCALAR")
          call input_hfcc_field(hfcc12(2), 42, ierr)
          if (ierr /= 0) cycle
          !!
        !! end of hyperfine coupling constant/curve (hfcc)
          !
        case("ABINITIO")
          !
          iabi = iabi + 1
          !
          call readu(w)
          !
          jref = 0
          jstate_ = 0
          iabi_ = 0
          !
          iobject_ = 0
          !
          ! for "-X" type objects we need to use the corresponding parent withoit "-X"
          !
          w = identify_parent_for_x(w)
          !
          loop_abinit_find : do iclass_ = 1,Nobjects
            !
            if (trim(w)==trim(CLASSNAMES(iclass_))) then
              !
              iobject_ = iclass_
              exit loop_abinit_find
            endif
            !
          enddo loop_abinit_find
          !
          if (iobject_==0) call report ("Unrecognized keyword (error 02): "//trim(w),.true.)
          !
          call reada(iTAG)
          !call StateStart(iTAG,iref)
          !
          call StateCheck(iTAG,iref)
          jref = iref
          !
          ! for nondiagonal terms
          if (nitems>3) call reada(iTAG)
          call StateCheck(iTAG,jref)
          !
          include_state = .false.
          !
          ielement = which_element(iref,jref,iobject_,iobject,field_,ierr)
          !
          if (ierr > 0) then
            iabi = iabi - 1
            do while (trim(w)/="".and.trim(w)/="END")
              call read_line(eof,iut) ; if (eof) exit
              call readu(w)
            enddo
            cycle
          endif
          !
          ! assign the abinitio counter
          !
          field_%iabi = iabi
          !
          iabi_ = iabi
          !
          !abinitio(iabi) = field
          !
          field => abinitio(iabi_)
          call set_field_refs(field,field_%iref,field_%iref,field_%istate,field_%jstate,field_%iTAG,field_%jTAG)
          call transfer_field_quantum_numbers(field_,field)
          !
          field%name = field_%name
          field%class = "ABINITIO-"//trim(w)
          !
        case default
          call report ("Unrecognized keyword (error 02): "//trim(w),.true.)
        end select
        !
        ! refnumbers of the states to couple
        !
        call read_line(eof,iut) ; if (eof) exit
        call readu(w)
        !
        do while (trim(w)/="".and.trim(w)/="END") !we read until the END the object input block
          !
          select case(w)
            !
          case("INTERPOLATIONTYPE")
            !
            call readu(w)
            field%interpolation_type = trim(w)
            !
          case("TYPE")
            !
            call readu(w)
            !
            field%type = trim(w)
            !
            if (nitems>2) then
              !
              ! the number of functions, diagonal +  couplings = n*(n+1)/2
              !
              call readi(i_t)
              !
              field%Nsubfunctions = (i_t+1)*(i_t)/2
              !
              if (.not.associated(field%Nsub_terms)) then 
                allocate(field%Nsub_terms(field%Nsubfunctions))
              endif
              !
              if (.not.associated(field%sub_type)) then
                 allocate(field%sub_type(field%Nsubfunctions))
              endif
              !
            endif
            !
          case("SUB-TYPES","SUB-TYPE")
            !
            if (field%Nsubfunctions==0) field%Nsubfunctions = Nitems-1
            !
            if (Nitems-1/=field%Nsubfunctions) then 
               call report ("Illegal number of fields in SUB-TYPE /= Ntypes*(Ntypes+1)/2)",.true.)
            endif
            !
            if (.not.associated(field%sub_type)) then
               allocate(field%sub_type(field%Nsubfunctions))
            endif
            !
            do i=2,Nitems
               call readu(field%sub_type(i-1))
            enddo 
            !
          case("NAME")
            !
            call reada(w)
            !
            field%name = trim(w)
            !
          case("LAMBDA")
            !
            call readi(field%lambda)
            field%lambdaj = field%lambda
            if (nitems>2) call readi(field%lambdaj)
            !
          case("OMEGA")
            !
            call readf(field%omegai)
            field%omegaj = field%omegai
            if (nitems>2) call readf(field%omegaj)
            !
          case("SHIFT","REFVALUE","REF","F1","V0","VE")
            !
            call readf(field%refvalue)
            !
          case("<X|LZ|Y>")
            !
            if (nitems<=2) call report ("Too few entries in "//trim(w),.true.)
            !
            item_ = 1
            do while (trim(w)/="".and.trim(w)/="END".and.item_<nitems)
              !
              call readu(w)
              !
              item_ = item_ + 1
              !
              select case (trim(w))
                !
              case('0')
                x_lz_y_ = 0
              case('I')
                x_lz_y_ = 1
              case('-I')
                x_lz_y_ = -1
              case('2*I','2I','I*2')
                x_lz_y_ = 2
              case('-2*I','-2I','-I*2')
                x_lz_y_ = -2
              case('3*I','3I','I*3')
                x_lz_y_ = 3
              case('-3*I','-3I','-I*3')
                x_lz_y_ = -3
              case('4*I','4I','I*4')
                x_lz_y_ = 4
              case('-4*I','-4I','-I*4')
                x_lz_y_ = -4
              case('5*I','5I','I*5')
                x_lz_y_ = 5
              case('-5*I','-5I','-I*5')
                x_lz_y_ = -5
              case('6*I','6I','I*6')
                x_lz_y_ = 6
              case('-6*I','-6I','-I*6')
                x_lz_y_ = -6
                !case('(-I)*N')
                !  call readi(x_lz_y_)
              case default
                call report ("Illegal input field"//trim(w)//"; SHOULD BE IN THE FORM I, -I, 2*I, -2*I...,(-i)*N",.true.)
              end select
              !
              if (item_==2) then
                !
                field%ix_lz_y = x_lz_y_
                !
                if (poten(field%istate)%ix_lz_y==1000) poten(field%istate)%ix_lz_y = field%ix_lz_y
                !
                if (poten(field%istate)%ix_lz_y/=field%ix_lz_y) then
                  !
                  write(out,"('input: ',a,2i4,' <x|lz|y> disagrees with the poten-value ',2i8)") &
                    trim(field%class),field%iref,field%jref,poten(field%istate)%ix_lz_y/=field%ix_lz_y
                  call report (" <x|lz|y> disagrees with the poten-value",.true.)
                  !
                endif
                !
              elseif(item_==3) then
                !
                field%jx_lz_y = x_lz_y_
                !
                ! poten can have only one ix_lz_y, i.e. diagonal, its jx_lz_y should not be used
                !
                if (poten(field%jstate)%ix_lz_y==1000) poten(field%jstate)%ix_lz_y = field%jx_lz_y
                !
                if (poten(field%jstate)%ix_lz_y/=field%jx_lz_y) then
                  !
                  write(out,"('input: ',a,2i4,' <x|lz|y> disagrees with previsouly given <x|Lz|z> value ',2i8)") &
                    trim(field%class),field%iref,field%jref,poten(field%istate)%ix_lz_y/=field%jx_lz_y
                  call report (" <x|lz|y> disagrees with the previsouly given <x|Lz|z>-value",.true.)
                  !
                endif
              endif
              !
            enddo
            !
          case("UNITS")
            !
            item_ = 1
            do while (trim(w)/="".and.trim(w)/="END".and.item_<nitems)
              !
              call readu(w)
              !
              item_ = item_ + 1
              !
              select case(w)
                !
              case ('BOHR', 'BOHRS')
                !
                unit_r = bohr
                !
                !if(trim(field%class(1:3))=="NAC") then
                !  write(out,"('Input error: NAC must be given in 1/Angstrom, not 1/bohr, please convert')")
                !  call report ("Input error: NAC must be given in 1/Angstrom, not 1/bohr, please convert",.true.)
                !endif
                !
              case ('ANG','ANGSTROM','ANGSTROMS')
                !
                unit_r = 1.0_rk
                !
              case ('CM-1')
                !
                unit_field = 1.0_rk
                !
              case ('EV')
                !
                unit_field = ev
                !
              case ('HARTREE','EH','A.U.','AU')
                !
                unit_field = hartree
                !
                select case(trim(field%class))
                case("DIPOLE","ABINITIO-DIPOLE")
                  unit_field = todebye
                case("QUADRUPOLE","ABINITIO-QUADRUPOLE")
                  unit_field = 1.0_rk
                end select
                !
              case ('EA0')
                !
                select case(trim(field%class))
                case("DIPOLE","ABINITIO-DIPOLE")
                  unit_field = todebye
                case("QUADRUPOLE","ABINITIO-QUADRUPOLE")
                  unit_field = 1.0_rk
                end select
                !
              case ('EA02')
                !
                select case(trim(field%class))
                case("DIPOLE","ABINITIO-DIPOLE")
                  unit_field = todebye
                case("QUADRUPOLE","ABINITIO-QUADRUPOLE")
                  unit_field = 1.0_rk
                end select
                !
              case ('DEBYE')
                !
                unit_field = 1.0_rk
                !
              case ('1/BOHR')
                ! used for NAC
                !
                unit_field = 1.0_rk/bohr
                !
              case default
                !
                call report ("Illegal input field"//trim(w),.true.)
                !
              end select
              !
            enddo
            !
          case("SYM","SYMMETRY")
            !
            item_ = 1
            do while (trim(w)/="".and.trim(w)/="END".and.item_<nitems)
              !
              call readu(w)
              !
              item_ = item_ + 1
              !
              select case(w)
                !
              case ('G')
                !
                field%parity%gu = 1
                !
              case ('U')
                !
                field%parity%gu = -1
                !
              case ('+')
                !
                field%parity%pm = 1
                !
              case ('-')
                !
                field%parity%pm = -1
                !
              case default
                !
                call report ("Illegal input field"//trim(w),.true.)
                !
              end select
              !
            enddo
            !
          case("WEIGHTING")
            !
            call readu(field%weighting%wtype)
            !
            select case (trim(field%weighting%wtype))
            case ("PS1997")
              !
              call readf(field%weighting%alpha)
              call readf(field%weighting%Vtop)
              !
            case ("UNCERTAINTIES","UNCERTAINTY","GRID","WEIGHT","WEIGHTS","NONE","DEFAULT")
              !
              continue
              !
            case default
              !
              call report ("Unrecognized WEIGHTING option: "//trim(field%weighting%wtype),.true.)
              !
            end select
            !
          case("MORPHING","MORPH")
            !
            field%morphing = .true.
            !
          case("ADJUST")
            ! W. Somogyi : add specified constant value to all field values
            !              e.g for shifting PECs when there is a known error
            !
            call readf(field%adjust_val)
            !
            if (nitems>2) then
              call readu(w)
              !
              select case (trim(w))
                !
              case ('CM-1')
                !
                unit_adjust = 1.0_rk
                !
              case ('EV')
                !
                unit_adjust = ev
                !
              case ('HARTREE','EH','A.U.', 'AU')
                !
                unit_adjust = hartree
                !
                if (trim(field%class)=="DIPOLE") unit_adjust = todebye
                if (trim(field%class)=="QUADRUPOLE") unit_adjust = 1.0_rk
                !
              case ('EA0')
                !
                if (trim(field%class)=="DIPOLE") unit_adjust = todebye
                if (trim(field%class)=="QUADRUPOLE") unit_adjust = 1.0_rk
                !
              case ('EA02')
                !
                if (trim(field%class)=="DIPOLE") unit_adjust = todebye
                if (trim(field%class)=="QUADRUPOLE") unit_adjust = 1.0_rk
                !
              case ('DEBYE')
                !
                unit_adjust = 1.0_rk
                !
              case default
                !
                call report ("Illegal input field"//trim(w),.true.)
                !
              end select
            else
              unit_adjust = 1.0_rk
            endif
            !
            field%adjust_val = field%adjust_val * unit_adjust
            field%adjust = .true.
            !
          case("MOLPRO")
            !
            field%molpro = .true.
            !
          case("ASYMPTOTE")
            !
            call readf(field%asymptote)
            !
            intensity%asymptote = min(intensity%asymptote,field%asymptote)
            !
          case("INTEGRATION")
            !
            call readu(field%integration_method)
            !
          case("FACTOR")
            !
            field%complex_f = cmplx(1.0_rk,0.0_rk, kind=rk)
            field%factor = 1.0_rk
            !
            do while (item<min(Nitems,3))
              !
              call readu(w)
              !
              select case (trim(w))
                !
              case('I')
                field%complex_f = cmplx(0.0_rk,1.0_rk, kind=rk)
              case('-I')
                field%complex_f = cmplx(0.0_rk,-1.0_rk, kind=rk)
              case('SQRT(2)')
                field%factor =  field%factor*sqrt(2.0_rk)
              case('-SQRT(2)')
                field%factor = -field%factor*sqrt(2.0_rk)
              case default
                read(w,*,iostat=ierr) x0
                if(ierr ==0) then
                  field%factor = field%factor*x0
                else
                  write(out, '(A)') 'Fatal error reading FACTOR. Trying to read as a number: ' // trim(w)
                  write(out, '(A)') 'Stopping now. Please check the input.'
                  stop
                endif
              end select
              !
            enddo
            !
            !
          case("FIT_FACTOR")
            !
            call readf(field%fit_factor)
            !
          case("COMPLEX")
            !
            call readu(w)
            !
            select case (trim(w))
              !
            case('0')
              field%complex_f = cmplx(0.0_rk,0.0_rk, kind=rk)
            case('I')
              field%complex_f = cmplx(0.0_rk,1.0_rk, kind=rk)
            case('-I')
              field%complex_f = cmplx(0.0_rk,-1.0_rk, kind=rk)
            case('1')
              field%complex_f = cmplx(1.0_rk,0.0_rk, kind=rk)
            case('SQRT(2)')
              field%complex_f = cmplx(sqrt(2.0_rk),0.0_rk, kind=rk)
            case('-SQRT(2)')
              field%complex_f = cmplx(-sqrt(2.0_rk),0.0_rk, kind=rk)
            case('I*SQRT(2)')
              field%complex_f = cmplx(0.0_rk,sqrt(2.0_rk), kind=rk)
            case('-I*SQRT(2)')
              field%complex_f = cmplx(0.0_rk,-sqrt(2.0_rk), kind=rk)
            case default
              call report ("Illegal input field"//trim(w),.true.)
            end select
            !
          case("<")
            !
            call report ("Braket input structure < | | > is obsolete ",.true.)
            !
            if (Nitems/=9) call report ("Illegal number of characters in the bra-ket field, has to be 9",.true.)
            !
            field%nbrakets = field%nbrakets + 1
            ibraket = ibraket + 1
            !
            if (ibraket>4) then
              write(out,'("Two many bra-kets = ",i4," (maximum 4) ")') ibraket
              call report ("Two many bra-kets ",.true.)
            endif
            !
            call readi(field%braket(ibraket)%ilambda)
            call readf(field%braket(ibraket)%sigmai)
            !
            call readu(w)
            if (trim(w)/="|") call report ("Illegal character between bra and ket, has to be a bar |"//trim(w),.true.)
            !
            call readi(field%braket(ibraket)%jlambda)
            call readf(field%braket(ibraket)%sigmaj)
            call readu(w)
            if (trim(w)/=">") call report ("Illegal character after the bra-ket, has to be >"//trim(w),.true.)
            call readu(w)
            if (trim(w)/="=") call report ("Illegal character before the value of the bra-ket, has to be ="//trim(w),.true.)
            !
            call readf(field%braket(ibraket)%value)
            !
            istate = field%istate
            jstate = field%jstate
            !
            if (abs(field%braket(ibraket)%ilambda)/=poten(istate)%lambda.or. &
                abs(field%braket(ibraket)%jlambda)/=poten(jstate)%lambda) then
              write(out,'("bra-ket lambdas (",2i4,") do not agree with the state lambdas (",2i4,") ")') &
                field%braket(ibraket)%ilambda, &
                field%braket(ibraket)%jlambda,poten(istate)%lambda,poten(jstate)%lambda
              stop "Illegal bra-ket lambdas"
            endif
            !
            if ( nint( abs( 2.0*field%braket(ibraket)%sigmai ) )>nint( 2.0*field%spini ) .or. &
                nint( abs( 2.0*field%braket(ibraket)%sigmaj ) )>nint( 2.0*field%spinj ) ) then
              write(out,'("bra-ket sigmai (",2f8.1,") greater than the field spini (",2f8.1,") ")') &
                field%braket(ibraket)%sigmai,field%braket(ibraket)%sigmaj,field%spini,field%spinj
              stop "Illegal bra-ket sigmai"
            endif
            !
          case("SIGMA")
            !
            call readf(field%sigmai)
            field%sigmaj = field%sigmai
            if (nitems>2) call readf(field%sigmaj)
            !
          case("SPIN")
            !
            call readf(field%spini)
            field%spinj = field%spini
            if (nitems>2) call readf(field%spinj)
            field%multi = nint(2.0_rk*field%spini)+1
            field%jmulti = nint(2.0_rk*field%spinj)+1
            !
            if (mod(nint(2.0_rk*field%spini+1.0_rk),2)==0.and.integer_spin) then
              call report("The spin of the field is inconsistent with the multiplicity of J-s in J_list/Jrot (top)",.true.)
            endif
            !
          case("MULT","MULTIPLICITY")
            !
            call readi(field%multi)
            !
            if ( field%multi < 1 ) then ! check that multiplicity >=1
              !
              write(out,'(A,i4,A,i4,A)') "The multiplicity ",field%multi, " of field ", field%iref, " is less than one"
              call report("Error: multiplicity should be an integer greater or equal to one")
            endif
            !
            if (mod(field%multi,2)==0.and.integer_spin) then
              !
              write(out,'(A,i4," of the field ",i4," is inconsistent with multiplicity of jmin/jmax = ",2f8.1)') &
                "The multiplicity ", field%multi,field%iref,jmin,jmax
              write(out,'("Please check that Jrot at the top of input is integer/half-integer.")')
              call report("The multiplicity of the field is inconsistent with Jrot/Jlist")
              !
            endif
            !
            !if (mod(field%multi,2)==0) integer_spin = .true.
            !
            field%spini = real(field%multi-1,rk)*0.5_rk
            field%spinj = field%spini ! set the `ket' spin to the same value as the bra by default
            !
            field%jmulti = field%multi
            if (nitems>2) then
              call readi(field%jmulti)
              field%spinj = real(field%jmulti-1,rk)*0.5_rk
            endif
            !
          case("NPARAM","N","NPOINTS","NPARAMETERS")
            !
            ! Obsolete
            !
            call readi(Nparam)
            !
            if (Nparam<0) then
              call report ("The size of the potential is illegar (<1)",.true.)
            endif
            !
            field%Nterms = Nparam
            !
            ! this is for multiple entries of the number of paramters used for coupled representaitons
            if (Nitems>=3) then
              !
              if (.not.associated(field%Nsub_terms)) then 
                allocate(field%Nsub_terms(Nitems-1))
              else 
                if (Nitems-1/=field%Nsubfunctions) then 
                   call report ("Illegal number of fields in NPARAMETERS /= Ntypes)",.true.)
                endif
              endif
              !
              field%Nsub_terms(1) = Nparam
              !
              do i=2,field%Nsubfunctions
                call readi(field%Nsub_terms(i))
              enddo 
              !
              !call readi(field%Nsub_terms(3))
              !
              field%Nterms = sum(field%Nsub_terms(1:field%Nsubfunctions))
              !
            endif
            !
          case("VALUES")
            !
            ! by Lorenzo Lodi
            ! find the number of points/parameters in input
            !
            Nparam_check = 0
            !write(my_fmt, '(A,I0,A)') '(A',cl,')'
            !
            call input_options(echo_lines=.false.)
            !
            if (field%molpro.and.(field%ix_lz_y==1000.or.field%jx_lz_y==1000)) then
              write(out,"('For MOLPRO-X representaion please define <x|lz|y>',a,2i4)") trim(field%class),field%iref,field%jref
              stop '<x|lz|y> is undefined in dipole-x or spin-orbit-x'
            endif
            !
            do while (trim(w)/="END")
              !
              call read_line(eof,iut) ; if (eof) exit
              !
              call readu(w)
              !
              Nparam_check = Nparam_check+1
              !
            enddo
            !
            Nparam_check = Nparam_check-1
            !
            if( job%zEchoInput) call input_options(echo_lines=.true.)
            !
            if (trim(w) /= "END") then
              call report ("ERROR: Cannot find `END' statement)",.true.)
            endif
            !
            ! go back to beginning of VALUES block and reset `w' to original value
            do i=1, Nparam_check+1
              backspace(unit=iut)
            enddo
            !
            w = "VALUES"
            !
            Nparam = Nparam_check
            !
            if (Nparam <= 0) then
              call report ("ERROR: Number of points or parameters <= 0 )",.true.)
            endif
            !
            field%Nterms = Nparam
            !
            ! Allocation of the grids
            !
            allocate(field%value(Nparam),field%forcename(Nparam),field%grid(Nparam),field%weight(Nparam),stat=alloc)
            call ArrayStart(trim(field%type),alloc,Nparam,kind(field%value))
            call ArrayStart(trim(field%type),alloc,Nparam,kind(field%grid))
            call ArrayStart(trim(field%type),alloc,Nparam,kind(field%weight))
            !
            allocate(field%link(Nparam),stat=alloc)
            call ArrayStart(trim(field%type),alloc,3*Nparam,ik)
            !
            allocate(field%fit_range(Nparam),stat=alloc)
            call ArrayStart(trim(field%type),alloc,Nparam,rk)
            !
            field%value = 0
            field%forcename = 'dummy'
            field%weight = 0
            !
            ! initialise fitting ranges
            !
            iparam = 0
            !
            do while (trim(w)/="".and.iparam<Nparam.and.trim(w)/="END")
              !
              call read_line(eof,iut) ; if (eof) exit
              !
              iparam = iparam+1
              !
              select case(trim(field%type))
                !
              case("GRID")
                !
                call readu(w)
                !
                if (trim(w)=="END") call report("Two many grid-entries in the field "//trim(field%name)// &
                                                " (or N is too small)",.true.)
                !
                !call readf(f_t)
                read(w,*) f_t
                field%grid(iparam) = f_t*unit_r
                !
                call readf(f_t)
                field%value(iparam) = f_t*unit_field
                !
                ! these fields are to link to other parameters in the refinement
                !
                field%link(iparam)%iobject = 0
                field%link(iparam)%ifield = 0
                field%link(iparam)%iparam = 0
                !
                write(field%forcename(iparam),"(f8.4)") field%grid(iparam)
                !
                field%weight(iparam) = 0
                !
                if(nitems>=3) then
                  !
                  call readu(w)
                  !
                  if (trim(w(1:1))=="F") then
                    !
                    field%weight(iparam) = 1.0_rk
                    !
                    if (nitems>=4) call readu(w)
                    !
                    ! Counting paramaters to fit
                    !
                    fitting%parmax = fitting%parmax + 1
                    !
                  elseif(trim(field%class(1:4))=="ABIN") then
                    !
                    read(w,*) field%weight(iparam)
                    !
                  endif
                  !
                  if(trim(w(1:1))=="L".and.nitems>5) then
                    !
                    call readi(field%link(iparam)%iobject)
                    call readi(field%link(iparam)%ifield)
                    call readi(field%link(iparam)%iparam)
                    !
                    ! set the weight of the linked parameter to zero
                    !
                    field%weight(iparam) = 0
                    !
                  endif
                  !
                  if(trim(w(1:1))=="R".and.Nitems>=item+2) then
                    !
                    call readf(field%fit_range(iparam)%min)
                    call readf(field%fit_range(iparam)%max)
                    field%fit_range(iparam)%set = .true.
                    !
                  endif
                  !
                endif
                !
                job%total_parameters = job%total_parameters + 1
                !
              case ("NONE")
                !
                call report ("The field type (e.g. GRID) is undefined for the current field "//trim(w),.true.)
                !
              case default
                !
                if (nitems<2) then
                  !
                  write(out,"(a,i4)") "wrong number of records for an Analytic field-type," // &
                    "must be two at least (name value)",nitems
                  call report ("illegal number of records (<2) in the current field-line "//trim(w),.true.)
                  !
                endif
                !
                ! these fields are to link to other parameters in the refinement
                !
                field%link(iparam)%iobject = 0
                field%link(iparam)%ifield = 0
                field%link(iparam)%iparam = 0
                !
                call readu(field%forcename(iparam))
                call readf(f_t)
                !
                field%value(iparam) = f_t*unit_field
                !
                field%weight(iparam) = 0
                !
                if(nitems>=3) then
                  !
                  call readu(w)
                  !
                  if (trim(w(1:1))=="F") then
                    !
                    field%weight(iparam) = 1.0_rk
                    !
                    if (nitems>=4) call readu(w)
                    !
                    ! counting "paramters" (or here grid points) to fit
                    fitting%parmax = fitting%parmax + 1
                    !
                  elseif(trim(w(1:1))/="L".and.trim(w(1:1))/="R") then
                    !
                    ! old input?
                    !
                    field%weight(iparam) = f_t
                    read(w,*) field%value(iparam)
                    !
                    if (nitems>=4) call readu(w)
                    !
                  endif
                  !
                  if(trim(w(1:1))=="L".and.Nitems>=item+3) then
                    !
                    call readi(field%link(iparam)%iobject)
                    call readi(field%link(iparam)%ifield)
                    call readi(field%link(iparam)%iparam)
                    !
                    ! set the weight of the linked parameter to zero
                    !
                    field%weight(iparam) = 0
                    !
                  endif
                  !
                  if(trim(w(1:1))=="R".and.Nitems>=item+2) then
                    !
                    call readf(field%fit_range(iparam)%min)
                    call readf(field%fit_range(iparam)%max)
                    field%fit_range(iparam)%set = .true.
                    !
                  endif
                  !
                endif
                !
                job%total_parameters = job%total_parameters + 1
                !
              end select
              !
            enddo
            !
            call readu(w)
            !
            if (iparam/=Nparam.or.(trim(w)/="".and.trim(w)/="END")) then
              !
              print "(2a,2i6)","wrong number of rows in section: ",trim(field%name),iparam,Nparam
              call report("illegal number of rows in a section: "//trim(w),.true.)
              !
            endif
            !
          case default
            !
            call report ("Unrecognized keyword (error 03): "//trim(w),.true.)
            !
          end select
          !
          call read_line(eof,iut) ; if (eof) exit
          call readu(w)
        enddo
        !
        if (trim(field%class(1:4))=="ABIN" .and. associated(field%weight)) then
          select case (trim(field%weighting%wtype))
          case ("UNCERTAINTIES","UNCERTAINTY")
            do iparam = 1, field%Nterms
              if (field%weight(iparam) > small_) then
                field%weight(iparam) = 1.0_rk / field%weight(iparam)
              else
                field%weight(iparam) = 0.0_rk
              endif
            enddo
          end select
        endif
        !
      case("SYMGROUP","SYMMETRY","SYMM","SYM","SYM_GROUP")
        !
        if (symmetry_defined) then
          !
          write (out,"('input: Symmetry is already defined, SYMGROUP should not apear after INTENSITY')")
          stop 'input - SYMGROUP should not apear after INTENSITY'
          !
        endif
        !
        call readu(w)
        !
        job%symmetry = trim(w)
        !
        if (trim(job%symmetry)=="CS") job%symmetry = "CS(M)"
        if (trim(job%symmetry)=="C2V") job%symmetry = "C2V(M)"
        !
        if (trim(job%symmetry)/="CS(M)".and.trim(job%symmetry)/="C2V(M)") then
          call report ("SYMGROUP: ONLY CS(M) or C2V(M) are allowed, not "//trim(w),.true.)
        endif
        !
        ! Initialize the group symmetry
        !
        call SymmetryInitialize(job%symmetry)
        !
        symmetry_defined = .true.
        !
        allocate(job%isym_do(sym%Nrepresen),stat=alloc)
        if (alloc/=0)  stop 'input, isym_do - out of memory'
        !
        job%isym_do = .true.
        !
      case("INTENSITY")
        !
        ! skip if intensity NONE
        !
        if (Nitems>1) then
          call readu(w)
          if (trim(w)=="NONE".or.trim(w)=="OFF") then
            do while (trim(w)/="".and.trim(w)/="END")
              call read_line(eof,iut) ; if (eof) exit
              call readu(w)
            enddo
            cycle
          endif
        endif
        !
        if (Nestates==0) then
          !
          write (out,"('input: INTENSITY cannot appear before anypoten entries')")
          stop 'input - INTENSITY defined before all poten entries'
          !
        endif
        !
        if (.not.symmetry_defined) then
          !
          ! Initialize symmetry if it has not been done before
          !
          if ((m1<small_.or.m2<small_).and.(trim(symbol1)=="Undefined".or.trim(symbol2)=="Undefined")) then
            write(out,"('at least one of MASSES or ATOMS should be defined before INTENSITY')")
            call report("either masses or atom should be defined before INTENSITY",.true.)
          endif
          !
          if ( ( m1>0.and.abs(m1-m2)<small_ ).or.( trim(symbol1)/="Undefined".and.trim(symbol1)==trim(symbol2) ) ) then
            !
            job%symmetry = "C2V(M)"
            !
          else
            !
            job%symmetry = "CS(M)"
            !
          endif
          !
          ! Initialize the group symmetry
          !
          call SymmetryInitialize(job%symmetry)
          !
          symmetry_defined = .true.
          !
          allocate(job%isym_do(sym%Nrepresen),stat=alloc)
          if (alloc/=0)  stop 'input, isym_do - out of memory'
          !
          job%isym_do = .true.
          !
        endif
        !
        allocate(intensity%gns(sym%Nrepresen),intensity%isym_pairs(sym%Nrepresen),stat=alloc)
        if (alloc/=0) stop 'input, intensity-arrays - out of memory'
        !
        ! defauls values
        !
        intensity%gns = -1
        forall(i=1:sym%Nrepresen) intensity%isym_pairs(i) = 1
        !
        if (sym%Nrepresen==4) then
          !
          intensity%isym_pairs(1:2) = 1
          intensity%isym_pairs(3:4) = 2
          !
        else
          !
          intensity%isym_pairs(:) = 1
          !
        endif
        !
        call read_line(eof,iut) ; if (eof) exit
        call readu(w)
        !
        do while (trim(w)/="".and.trim(w)/="END")
          !
          select case(w)
            !
          case('NONE','ABSORPTION','EMISSION','PARTFUNC')
            !
            intensity%action = trim(w)
            !
            !if (trim(intensity%action)=='DIPOLE-TM') intensity%action = 'TM'
            !
            ! L Lodi: character length must be specified in the array constructor for Fortran 2003 conformance
            if (any(trim(intensity%action)==(/ character(len=wl) :: 'ABSORPTION','EMISSION','PARTFUNC'/))) then
              !
              action%intensity = .true.
              intensity%do = .true.
              !
            endif
            !
          case ('RWF')
            !
            action%RWF = .true.
            !
            if (nitems>1) call readi(intensity%N_RWF_Order)
            !
            write(out, '(a)') 'Raman Wavefunctions have been discontinued in Duo'
            stop 'Raman Wavefunctions have been removed from Duo'
            !
            ! we will need the vibrational basis for RWF
            !
            job%basis_set  = 'KEEP'
            !
          case ('LANDE')
            !
            intensity%lande_calc= .true.
            !
          case('LINELIST')
            !
            call reada (intensity%linelist_file)
            !
          case('MATELEM','RICHMOL')
            !
            intensity%matelem = .true.
            !
          case('STATES-ONLY','STATES_ONLY')
            !
            intensity%states_only = .true.
            !
          case('RAMAN','POLARIZABILITY')
            !
            action%raman = .true.
            !
          case('QUADRUPOLE')
            !
            action%quadrupole = .true.
            intensity%tqm = .true.
            !
          case('MAGDIPOLE','MAGNETIC')
            !
            action%magdipole = .true.
            !action%overlap = .true.
            !
          case('OVERLAP')
            !
            intensity%overlap = .true.
            if (nitems>1) call readu(w)
            if (trim(w)=="  OFF") intensity%overlap = .false.
            !
          case('RENORM','RENORMALIZE')
            !
            intensity%renorm = .true.
            job%basis_set='KEEP'
            !
            ! renormalisation feature assumes unbound states only with interpolation
            intensity%unbound = .true.
            intensity%bound = .false.
            intensity%interpolate = .true.
            intensity%bound_filter = .true.
            !
          case('BOUND')
            !
            intensity%bound = .true.
            intensity%bound_filter = .true.
            job%basis_set='KEEP'
            intensity%unbound_lower = .false.
            intensity%unbound_upper = .false.
            !
          case('UNBOUND')
            !
            intensity%unbound = .true.
            intensity%bound_filter = .true.
            job%basis_set='KEEP'
            !
            if (nitems>1) then 
               call readu(w)
               !
               select case (trim(w))
                  !
               case ("UPPER") 
                  intensity%unbound_upper = .true.
                  intensity%unbound_lower = .false.
               case ("LOWER") 
                  intensity%unbound_lower = .true.
                  intensity%unbound_upper = .false.
               case ("INTERPOLATE") 
                  intensity%interpolate = .true.
               case ("RENORM")
                  intensity%interpolate = .true.
                  intensity%renorm = .true.
                  job%basis_set='KEEP'
               case default
                  call report ("Unrecognized UNBOUND option "//trim(w),.true.)
               end select
               !
            endif
            !
          case('VIB-DIPOLE','MU','TDM','PRINT-TDM')
            !
            intensity%tdm = .true.
            !
            if (nitems>1) call readu(w)
            if (trim(w)=="OFF") intensity%tdm = .false.
            !
          case('VIB-QUADRUPOLE')
            !
            intensity%tqm = .true.
            !
            if (nitems>1) call readu(w)
            if (trim(w)=="OFF") intensity%tqm = .false.
            !
          case('THRESH_INTES','THRESH_TM','THRESH-INTES','THRESH_INTENS','THRESH-INTENS')
            !
            call readf(intensity%threshold%intensity)
            !
          case('THRESH_LINE','THRESH_LINESTRENGHT','THRESH_EINSTEIN','THRESH-EINSTEIN')
            !
            call readf(intensity%threshold%linestrength)
            !
          case('THRESH_DIPOLE')
            !
            call readf(intensity%threshold%dipole)
            !
          case('THRESH_QUADRUPOLE')
            !
            call readf(intensity%threshold%quadrupole)
            !
          case('THRESH_COEFF','THRESH_COEFFICIENTS')
            !
            call readf(intensity%threshold%coeff)
            !
          case('THRESH_BOUND','THRESH_DENSITY','THRESH_BOUND_DENSITY')
            !
            ! in some cases (omega) we will need more entries than nestates
            if (Nestates<Nitems-1) then 
              deallocate(intensity%threshold%bound_density)
              allocate(intensity%threshold%bound_density(Nitems-1),stat=alloc)
              intensity%threshold%bound_density = sqrt(small_)
            endif
            !
            do i = 1,min(Nitems-1,size(intensity%threshold%bound_density))
              call readf(intensity%threshold%bound_density(i))
              intensity%threshold%bound_density(i+1:) = intensity%threshold%bound_density(i)
            enddo
            !
          case('THRESH_BOUND_RMAX')
            !
            if (Nitems<2) intensity%threshold%bound_rmax = sqrt(safe_max)
            !
            ! in some cases (omega) we will need more entries than nestates
            if (Nestates<Nitems-1) then 
              deallocate(intensity%threshold%bound_rmax)
              allocate(intensity%threshold%bound_rmax(Nitems-1),stat=alloc)
            endif
            !
            do i = 1,min(Nitems-1,size(intensity%threshold%bound_rmax))
              call readf(intensity%threshold%bound_rmax(i))
              intensity%threshold%bound_rmax(i+1:) = intensity%threshold%bound_rmax(i)
            enddo
            !
            intensity%use_bound_rmax = .true.
            !
          case('PRINT_BOUND_EPSILON','PRINT_BOUND_EPS','PRINT_BOUND_DENSITY')
            !
            intensity%bound_eps_print = .true. 
            !
          case('THRESH_AVERAGE_DENSITY')
            !
            ! in some cases (omega) we will need more entries than nestates
            if (Nestates<Nitems-1) then 
              deallocate(intensity%threshold%bound_aver_density)
              allocate(intensity%threshold%bound_aver_density(Nitems-1),stat=alloc)
              intensity%threshold%bound_aver_density = sqrt(small_)
            endif
            !
            do i = 1,min(Nitems-1,size(intensity%threshold%bound_aver_density))
              call readf(intensity%threshold%bound_aver_density(i))
              intensity%threshold%bound_aver_density(i+1:) = intensity%threshold%bound_aver_density(i)
            enddo
            !
          case('THRESH_DELTA_R')
            !
            call readf(intensity%threshold%deltaR_dens)
            !
          case('TEMPERATURE')
            !
            call readf(intensity%temperature)
            !
          case('QSTAT','PARTITION','PART_FUNC','Q','PART-FUNC')
            !
            call readf(intensity%part_func)
            !
          case ("NSPIN","NUCLEAR-SPIN","NSPINS")
            !
            if ((m1<small_.or.m2<small_).and.(trim(symbol1)=="Undefined".or.trim(symbol2)=="Undefined")) &
              call report("masses or atom should be defined before nuclear-spins",.true.)
            !
            call readf(Nspin1)
            call readf(Nspin2)
            !
            call define_gns_factor(nspin1,nspin2)
            !
          case('GNS')
            !
            i = 0
            !
            do while (item<Nitems.and.i<sym%Nrepresen)
              !
              i = i + 1
              call readf(intensity%gns(i))
              !
              ! currently with Cs(M) we have to allow for all symmetries
              !
              !if (intensity%gns(i)<small_) job%isym_do(i) = .false.
              !
            enddo
            !
            if (i/=sym%Nrepresen.and.sym%Nrepresen==2) then
              !
              intensity%gns(2) = intensity%gns(1)
              !
            elseif (i/=sym%Nrepresen.and.sym%Nrepresen==2) then
              !
              write (out,"('input: illegal number entries in gns: ',i8,' /= ',i8)") i,sym%Nrepresen
              stop 'input - illegal number entries in gns'
              !
            endif
            !
          case('SELECTION','SELECTION_RULES','SELECT','PAIRS')
            !
            i = 0
            !
            do while (trim(w)/="".and.i<sym%Nrepresen)
              !
              i = i + 1
              !
              call readi(intensity%isym_pairs(i))
              !
            enddo
            !
            if (i/=sym%Nrepresen) then
              !
              write (out,"('input: illegal number entries in SELECTION: ',i8,' /= ',i8)") i,sym%Nrepresen
              stop 'input - illegal number entries in SELECTION'
              !
            endif
            !
          case('ZPE')
            !
            call readf(intensity%zpe)
            job%zpe = intensity%zpe
            job%shift_to_zpe = .false.
            !
          case('J','JLIST','JROT')
            !
            call readf(intensity%j(1))
            !
            if (nitems>3) then
              call readu(w)
              if (trim(w)/="-") call report ("Unrecognized delimeter, can be comma or dash "//trim(w),.true.)
            endif
            !
            call readf(intensity%j(2))
            !
          case('FREQ-WINDOW','FREQ','NU','FREQUENCY')
            !
            call readf(intensity%freq_window(1))
            call readf(intensity%freq_window(2))
            !
            if (intensity%freq_window(1)<small_) intensity%freq_window(1) = -small_
            !
          case('NPOINTS')
            !
            call readi(intensity%npoints)
            if (mod(intensity%npoints,2)==2) intensity%npoints = intensity%npoints + 1
            !
          case('GAMMA','FWHM')
            !
            call readf(intensity%gamma)
            !
          case('LORENTZIAN','GAUSSIAN')
            !
            intensity%RWF_type  = trim(w)
            !
            call readf(intensity%gamma)
            !
          case('ENERGY')
            !
            call readu(w)
            !
            do while (trim(w)/="")
              !
              select case(w)
                !
              case("LOWER","LOW","L")
                !
                call readf(intensity%erange_low(1))
                call readf(intensity%erange_low(2))
                !
                if (intensity%erange_low(1)<small_) intensity%erange_low(1)= -small_
                !
              case("UPPER","UPP","UP","U")
                !
                call readf(intensity%erange_upp(1))
                call readf(intensity%erange_upp(2))
                !
                if (intensity%erange_upp(1)<small_) intensity%erange_upp(1)=-small_
                !
              end select
              !
              call readu(w)
              !
            enddo
            !
            !case('LOWER','LOW','L')
            !  !
            !  call readu(w)
            !  !
            !  call input_quanta(w,intensity%lower)
            !  !
            !case('UPPER','UP','U')
            !  !
            !  call readu(w)
            !  !
            !  call input_quanta(w,intensity%upper)
            !  !
          case default
            !
            call report ("Unrecognized keyword (error 04): "//trim(w),.true.)
            !
          end select
          !
          call read_line(eof,iut) ; if (eof) exit
          call readu(w)
          !
        enddo
        !
        if (trim(intensity%action) == 'ABSORPTION'.or.trim(intensity%action) == 'EMISSION') then
          !
          ! define the selection pairs by gns if not yet defined
          !
          i_t = 0
          !
          do i = 1,sym%Nrepresen
            !
            if (intensity%isym_pairs(i)/=0) cycle
            !
            do j = 1,sym%Nrepresen
              !
              if (i/=j.and.intensity%isym_pairs(j)==0.and.intensity%gns(i)==intensity%gns(j)) then
                !
                i_t = i_t + 1
                !
                intensity%isym_pairs(i) = i_t
                intensity%isym_pairs(j) = i_t
                !
              endif
              !
            enddo
            !
          enddo
          !
        endif
        !
      case default
        call report ("Principal keyword "//trim(w)//" not recognized",.true.)
      end select
      !
    end do
    !
    Nestates = iobject(1)
    !
    ! check if the symmetry is consistent with the type of the molecule 
    if (m1>0.and.m2>0.or.symbol1==symbol2) then 
      if (abs(m1-m2)<sqrt(small_).and.trim(job%symmetry)/="C2V(M)") then
        write (out,'("Symmetry of homonuclear molecule must be C2v")')
        stop "Symmetry of homonuclear molecule must be C2v"
      endif
    endif
    !
    ! make sure job%vibmax is not larger than npoints
    do i = 1,Nestates
      if ( job%vibmax(i) == 1e8 ) job%vibmax(i) = grid%npoints-1
    enddo
    !
    if (Nestates<1) call report ("At least one POTEN object must be present (abinitio poten does not count)",.true.)
    !
    if (nstate_listed/=Nestates) then
      loop_istate_pot_check: do istate=1,nstate_listed
        !
        do jstate=1,Nestates
          !
          if (trim( poten(jstate)%iTAG )==trim( States_list(istate) ) ) then
            cycle loop_istate_pot_check
          endif
        enddo
        !
        write(out,"('Input error: State ',a,' was not found in the input, check the STATES line')") trim(States_list(istate))
        stop "Input error: State not found in the input, check STATES line"
        !
      enddo loop_istate_pot_check
    endif
    !
    Nspinorbits = iobject(2)
    Nl2   = iobject(3)
    Nlxly = iobject(4)
    Nss   = iobject(5)
    Nsso  = iobject(6)
    Nbobrot  = iobject(7)
    Nsr = iobject(8)
    Ndiabatic = iobject(9)
    Nlambdaopq = iobject(10)
    Nlambdap2q = iobject(11)
    Nlambdaq = iobject(12)
    Nnac = iobject(13)
    Nbobvib  = iobject(14)
    Nlambdam = iobject(15)
    Nlambdan = iobject(16)
    Nso_eta  = iobject(17)
    Nss_theta = iobject(18)
    nMagneticRotDipoles = iobject(Nobjects-5)
    nMagneticDipoles = iobject(Nobjects-4)
    nQuadrupoles = iobject(Nobjects-3)
    Ndipoles = iobject(Nobjects)
    Nabi  = iabi
    !
    ! For each NAC field, auto-generate the second-order kinetic matrix K = -(W^(1))^2 = W^(1) * (W^(1))^T
    ! (both diagonal DBOCs K_ii and, for N >= 3, off-diagonal K_ij) as diabatic fields of type "NAC",
    ! unless a diabatic field for that state / state-pair is already present in the input.
    lool_NAC: do iNAC = 1,Nnac
      !
      ! diagonal diabatic #1 (iref)
      !
      skip_diabatic = .false.
      do istate=1,Ndiabatic
        if ( diabatic(istate)%iref==diabatic(istate)%jref .and. &
             nac(iNAC)%iref==diabatic(istate)%iref ) then
          skip_diabatic = .true.
          exit
        endif
      enddo
      !
      if (.not.skip_diabatic) then
        !
        Ndiabatic = Ndiabatic + 1
        iobject(9) = Ndiabatic
        !
        field  => diabatic(Ndiabatic)
        field_ => nac(iNAC)
        !
        call set_field_refs(field,nac(iNAC)%iref,nac(iNAC)%iref, &
                            nac(iNAC)%istate,nac(iNAC)%istate,nac(iNAC)%iTAG,nac(iNAC)%iTAG)
        call transfer_field_quantum_numbers(field_,field)
        !
        field%class = trim(CLASSNAMES(9))
        field%type = "NAC"
        field%name = "DBOC_"//trim(nac(iNAC)%iTAG)
        !
      endif
      !
      ! diagonal diabatic #2 (jref)
      !
      skip_diabatic = .false.
      do istate=1,Ndiabatic
        if ( diabatic(istate)%iref==diabatic(istate)%jref .and. &
             nac(iNAC)%jref==diabatic(istate)%iref ) then
          skip_diabatic = .true.
          exit
        endif
      enddo
      !
      if (.not.skip_diabatic) then
        !
        Ndiabatic = Ndiabatic + 1
        iobject(9) = Ndiabatic
        !
        field   => diabatic(Ndiabatic)
        field_  => nac(iNAC)
        !
        call set_field_refs(field,nac(iNAC)%jref,nac(iNAC)%jref, &
                            nac(iNAC)%jstate,nac(iNAC)%jstate,nac(iNAC)%jTAG,nac(iNAC)%jTAG)
        call transfer_field_quantum_numbers(field_,field)
        !
        field%class = trim(CLASSNAMES(9))
        field%type = "NAC"
        field%name = "DBOC_"//trim(nac(iNAC)%jTAG)
        !
      endif
      !
    enddo lool_NAC
    !
    ! Off-diagonal second-order NAC couplings K_ij (i /= j) for N >= 3 when nac(i) and nac(j) share a state
    !
    do i = 1,Nnac
      do j = i+1,Nnac
        iref = 0 ; jref = 0
        if ( nac(i)%iref==nac(j)%iref ) then
          iref = nac(i)%jref ; istate_ = nac(i)%jstate ; iTAG = nac(i)%jTAG
          jref = nac(j)%jref ; jstate_ = nac(j)%jstate ; jTAG = nac(j)%jTAG
        elseif ( nac(i)%iref==nac(j)%jref ) then
          iref = nac(i)%jref ; istate_ = nac(i)%jstate ; iTAG = nac(i)%jTAG
          jref = nac(j)%iref ; jstate_ = nac(j)%istate ; jTAG = nac(j)%iTAG
        elseif ( nac(i)%jref==nac(j)%iref ) then
          iref = nac(i)%iref ; istate_ = nac(i)%istate ; iTAG = nac(i)%iTAG
          jref = nac(j)%jref ; jstate_ = nac(j)%jstate ; jTAG = nac(j)%jTAG
        elseif ( nac(i)%jref==nac(j)%jref ) then
          iref = nac(i)%iref ; istate_ = nac(i)%istate ; iTAG = nac(i)%iTAG
          jref = nac(j)%iref ; jstate_ = nac(j)%istate ; jTAG = nac(j)%iTAG
        endif
        if ( iref==0 .or. iref==jref ) cycle
        if ( iref>jref ) then
          i_t = iref    ; iref    = jref    ; jref    = i_t
          i_t = istate_ ; istate_ = jstate_ ; jstate_ = i_t
          w   = iTAG    ; iTAG    = jTAG    ; jTAG    = w
        endif
        skip_diabatic = .false.
        do istate=1,Ndiabatic
          if ( (diabatic(istate)%iref==iref .and. diabatic(istate)%jref==jref) .or. &
               (diabatic(istate)%iref==jref .and. diabatic(istate)%jref==iref) ) then
            skip_diabatic = .true.
            exit
          endif
        enddo
        if (.not.skip_diabatic) then
          Ndiabatic = Ndiabatic + 1
          iobject(9) = Ndiabatic
          field  => diabatic(Ndiabatic)
          field_ => nac(i)
          call set_field_refs(field,iref,jref,istate_,jstate_,iTAG,jTAG)
          call transfer_field_quantum_numbers(field_,field)
          field%class = trim(CLASSNAMES(9))
          field%type = "NAC"
          field%name = "K2_NAC_"//trim(iTAG)//"_"//trim(jTAG)
        endif
      enddo
    enddo
    !
    ! For the magnetic dipole spectra calculations, use Lx to define the (EAM part of the) magnetic dipole moment
    ! unless it is defined directly using MAGNETIC field.
    lool_Lx: do ilxly = 1,Nlxly
      !
      ! only needed if action%magdipole is active for magnetic intensities 
      !
      if (.not.action%magdipole) cycle  
      !
      ! Check if it has been defined before
      skip_magnetic = .false.
      do istate=1,nMagneticDipoles
        if ( magnetictm(ilxly)%iref==magnetictm(istate)%iref .and. magnetictm(ilxly)%jref==magnetictm(istate)%jref ) then
          skip_magnetic = .true.
          exit
        endif
      enddo
      !
      if (.not.skip_magnetic) then
        !
        nMagneticDipoles = nMagneticDipoles + 1
        iobject(Nobjects-4) = nMagneticDipoles
        !
        field  => magnetictm(nMagneticDipoles)
        field_ => LxLy(ilxly)
        !
        field = field_
        !
        call transfer_field_properties(field_,field)
        !
        field%class = trim(CLASSNAMES(Nobjects-4))
        !
      endif
      !
    enddo lool_Lx
    !
    ! For the magnetic rotational dipole spectra calculations, use bob-rot to define the rotational magnetic dipole moment
    ! unless it is defined directly using MAGNETROT field.
    lool_ibobrot: do ibobrot = 1,Nbobrot
      !
      ! only needed if action%magdipole is active for magnetic intensities 
      !
      if (.not.action%magdipole) cycle  
      !
      ! Check if it has been defined before
      skip_magnetic = .false.
      do istate=1,nMagneticRotDipoles
        if ( magnetrot(ibobrot)%iref==magnetrot(ibobrot)%iref .and. magnetrot(ibobrot)%jref==magnetrot(ibobrot)%jref) then
          skip_magnetic = .true.
          exit
        endif
      enddo
      !
      if (.not.skip_magnetic) then
        !
        nMagneticRotDipoles = nMagneticRotDipoles + 1
        iobject(Nobjects-5) = nMagneticRotDipoles
        !
        field  => magnetrot(nMagneticRotDipoles)
        field_ => Bobrot(ibobrot)
        !
        field = field_
        !
        call transfer_field_properties(field_,field)
        !
        field%class = trim(CLASSNAMES(Nobjects-5))
        !
      endif
      !
    enddo lool_ibobrot
    !
    ! create a map with field distribution
    !
    do i = 1,Nobjects-6
      fieldmap(i)%Nfields = iobject(i)
    enddo
    !
    fieldmap(Nobjects-5)%Nfields = nMagneticRotDipoles
    fieldmap(Nobjects-4)%Nfields = nMagneticDipoles
    fieldmap(Nobjects-3)%Nfields = nQuadrupoles
    fieldmap(Nobjects-2)%Nfields = Nabi
    fieldmap(Nobjects-1)%Nfields = 1  ! Brot
    fieldmap(Nobjects)%Nfields = Ndipoles
    !
    Ntotalfields = sum(iobject(1:Nobjects))
    allgrids = .true.
    !
    if (.not.symmetry_defined) then
      !
      ! Initialize the group symmetry  (NB: use capital letters)
      !
      job%symmetry = "CS(M)"
      !
      call SymmetryInitialize(job%symmetry)
      !
      symmetry_defined = .true.
      !
      allocate(job%isym_do(sym%Nrepresen),stat=alloc)
      if (alloc/=0)  stop 'input, isym_do - out of memory'
      !
      job%isym_do = .true.
      !
      write(out,"('Symmetry was not specified. ',a,' is assumed based on the masses/atoms', /)") trim(job%symmetry)
      !
    endif
    ! !I think the following message should be outputed only if line intensity
    ! are computed, not all the time.
    !write(out,"('A dipole threshold of ',e18.8,' will be used')") intensity%threshold%dipole
    !
    if (iobject(1)/=nestates) then
      write(out,'("The number of states required ",i8," is inconcistent (smaller) with the number of PECs ",i8," included")') &
        nestates,iobject(1)
      stop "Illegal number of states: ipo/=nestates"
    endif
    !
    if ((trim(solution_method)=="LOBATTO".and.grid%nsub /= 6).or.(trim(solution_method)/="LOBATTO".and.grid%nsub == 6)) then
      write(out,"('Error: The grid 6 can be used without LOBATTO  (key word SOLUTIONMETHOD)')")
      write(out,"('solution_method, grid = ',a,i8)") trim(solution_method),grid%nsub
    endif
    !
    ! find lowest Jmin allowed by the spin and lambda
    ! this is done by computing all possible |Omegas| = | Lambda + Sigma |
    ! we assume Jmin=min( Omegas )
    !
    !lambda_ = 100
    !spin_ = lambda_

    ! for each term, find the minimum possible Omega and maximal spin
    do istate=1,Nestates
      omega_ = safe_max
      spin_   = poten(istate)%spini
      lambda_ = poten(istate)%lambda
      do i=0, nint( 2._rk * spin_ )
        sigma_=-spin_ + real(i, rk)
        omega_=min(omega_,abs(real(lambda_, rk) +sigma_) )
      end do
      poten(istate)%Omega_min = omega_
      !
      spin_max = max(spin_,spin_max)
    enddo
    !
    ! find globally minimum Omega
    omega_= safe_max
    do istate=1,Nestates
      if( poten(istate)%Omega_min < omega_) omega_ = poten(istate)%Omega_min
    enddo
    !
    !jmin_ = abs( real(lambda_) ) ;
    !if (.not.integer_spin) jmin_ = abs( real(lambda_)-0.5_rk )
    !
    !jmin_ = abs( real(lambda_)-abs(spin_) ) ! ; if (.not.integer_spin) jmin_ = jmin_-0.5_rk
    !
    !if (.not.integer_spin) jmin_ = abs(jmin_- 0.5_rk)
    !
    ! redefine the bound_aver_density and bound_denisty into a single criterium
    !
    do istate=1,min(size(intensity%threshold%bound_density),size(intensity%threshold%bound_aver_density))
      bound_density = intensity%threshold%bound_aver_density(istate)*intensity%threshold%deltaR_dens
      intensity%threshold%bound_density(istate) = max(intensity%threshold%bound_density(istate),bound_density)
      intensity%threshold%bound_aver_density(istate) = intensity%threshold%bound_density(istate)/intensity%threshold%deltaR_dens
    enddo
    !
    jmin = omega_
    if (jmax<jmin) jmax = jmin
    !
    jmin_global = Jmin
    !
    jmax_ = max(jmax,intensity%j(2))
    !
    if (associated(fitting%J_list)) then 
      jmax_ = max(jmax_,maxval(fitting%J_list))
    endif 
    !
    call setup_factorials_lookup(jmax_)
    !
    ! switch off the fitting for intensity calculations 
    if (action%intensity) then 
       if (action%fitting .and. intensity%use_fitting) then 
          action%fitting = .false. 
       endif
    endif
    !
    ! check the L2 terms:
    !
    !if (Nl2>nestates) then
    !  write(out,'("The number of L2 components ",i8," is inconsistent with the number of electronic states ",i8," included")') &
    !              Nl2,nestates
    !  stop "Illegal number of L2 components: Nl2>nestates"
    !endif
    !
    !do istate = 1,Nl2
    !  if (L2(il2)%iref/=poten(L2(il2)%istate)%iref) then
    !    write(out,'("For the state ",i4," the reference number of L2  = ",i8," is inconsistent with the ref-number of the" &
    !                 // " electronic states = ",i8)') istate,L2(istate)%iref,poten(istate)%iref
    !    stop "Illegal ref-number of L2 components: il2-ref/=ipot-ref"
    !  endif
    !enddo
    !

    if (action%hyperfine) call validate_hyperfine_spins()

    if( job%zEchoInput) write(out,"('(<--- End of the input.)'/)")

  contains
    subroutine read_spin(spin)
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      real(rk), intent(inout) :: spin
      character(len=cl) :: text
      integer :: spin_iostat

      if (spin>=0.0_rk) call report("HYPERFINE: a nuclear-spin value was supplied more than once.")
      call reada(text)
      read(text,*,iostat=spin_iostat) spin
      if (spin_iostat/=0) call report("HYPERFINE: invalid nuclear-spin value: "//trim(text))
      if (.not.ieee_is_finite(spin)) call report("HYPERFINE: nuclear spins must be finite.")
      if (spin<0.0_rk) call report("HYPERFINE: nuclear spins must be non-negative.")
      if (abs(spin-0.5_rk*anint(2.0_rk*spin))>10.0_rk*small_) &
        call report("HYPERFINE: nuclear spins must be integers or half-integers.")
    end subroutine read_spin

    subroutine validate_hyperfine_spins()
      use atomic_and_nuclear_data, only: get_z,get_a,get_m,nuclear_spin
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      real(rk) :: expected(2),supplied(2),spins_used(2)
      character(len=len(symbol1)) :: atoms(2)
      integer :: i,z,a,m,nactive,ninput

      if (trim(symbol1)=="Undefined".or.trim(symbol2)=="Undefined") &
        call report("HYPERFINE requires an explicit ATOMS specification.")
      atoms = [symbol1,symbol2]
      supplied = [hyperfine_setup%I1,hyperfine_setup%I2]
      ninput = count(supplied>=0.0_rk)
      if (ninput==1.and.supplied(1)<0.0_rk) &
        call report("HYPERFINE: I2 must be supplied together with I1. For one spin, use I or I1.")

      ! Read the nuclear spins of the specified isotopes from the internal database.
      do i=1,2
        z = get_z(atoms(i))
        a = get_a(atoms(i))
        m = get_m(atoms(i))
        if (z<=0.or.(index(atoms(i),'-')>0.and.a<=0)) then
          write(out,'(a,i0,3a)') 'HYPERFINE: cannot identify atom ',i,' (',trim(atoms(i)),').'
          call report("Cannot validate the nuclear spin from ATOMS.")
        endif
        if (a>0.and.m>=0) then
          expected(i) = nuclear_spin(z,a,m)
        elseif (a>0) then
          expected(i) = nuclear_spin(z,a)
        elseif (m>=0) then
          expected(i) = nuclear_spin(z,m=m)
        else
          expected(i) = nuclear_spin(z)
        endif
        if (.not.ieee_is_finite(expected(i)).or.expected(i)<0.0_rk) then
          write(out,'(a,i0,3a)') 'HYPERFINE: nuclear spin unavailable for atom ',i,' (',trim(atoms(i)),').'
          call report("Cannot validate the nuclear spin from the isotope database.")
        endif
      enddo

      ! If no input, use database values. 
      ! Otherwise, use the input values and warn if they differ from the database.
      ! If a nucleus has zero spin in the database, it cannot be assigned a non-zero value.
      spins_used = expected
      nactive = count(spins_used>10.0_rk*small_)
      if (ninput==0) write(out,'(/a)') 'HYPERFINE: using nuclear spins from the isotope database.'
      select case(nactive)
      case(0)
        call report("HYPERFINE: both isotope nuclei have zero spin. "// &
                    "Disable hyperfine calculations or check the isotope information.")
      case(1)
        ! DATABASE: Heteronuclear molecule with only one non-zero spin
        select case(ninput)
        case(1)
          do i=1,2
            if (expected(i)>10.0_rk*small_) spins_used(i) = supplied(1)
          enddo
        case(2)
          do i=1,2
            if (expected(i)<=10.0_rk*small_.and.supplied(i)>10.0_rk*small_) then
              write(out,'(a,i0,3a)') 'HYPERFINE: atom ',i,' (',trim(atoms(i)), &
                ') has zero nuclear spin in the database.'
              call report("HYPERFINE: a zero-spin isotope cannot be assigned a non-zero nuclear spin.")
            endif
          enddo
          spins_used = supplied
        end select
        hyperfine_case = 1
        write(out,'(a)') 'Hyperfine coupling case: single non-zero-spin nucleus, J + I = F.'
      case(2)
        if (trim(symbol1)==trim(symbol2)) then
          ! DATABASE: Homonuclear diatomic with two non-zero spins
          if (ninput>1) &
            call report("HYPERFINE: Homonuclear diatomics only require one common nuclear spin, not two values.")
          if (ninput==1) spins_used = supplied(1)
          if (sym%Nrepresen/=4) call report("Homonuclear hyperfine requires 4 symmetry irreps (C2v-like).")
          hyperfine_case = 2
          write(out,'(a)') 'Hyperfine coupling case: homonuclear, I1 + I2 = I, I + J = F.'
        else
          ! DATABASE: Heteronuclear diatomic with two non-zero spins
          if (ninput==1) &
            call report("HYPERFINE: both isotope nuclei have non-zero spin, but only one value was supplied. "// &
                        "Specify both I1 and I2 in ATOMS order. "// &
                        "To test zero spin, explicitly enter 0 for the corresponding nucleus.")
          if (ninput==2) spins_used = supplied
          hyperfine_case = 3
          write(out,'(a)') 'Hyperfine coupling case: heteronuclear, J + I1 = F1, F1 + I2 = F.'
        endif
      end select

      if (all(spins_used<=10.0_rk*small_)) &
        call report("Please disable hyperfine calculation, as both nuclear spins used are zero.")
      hyperfine_setup%I1 = spins_used(1)
      hyperfine_setup%I2 = spins_used(2)

      write(out,'(/a)') 'Hyperfine nuclear spins used:'
      do i=1,2
        write(out,'(a,i0,3a,f4.1)') '  Atom ',i,': ',trim(atoms(i)),', I = ',spins_used(i)
        if (abs(spins_used(i)-expected(i))>10.0_rk*small_) then
          write(out,'(a,i0,3a,f4.1,a,f4.1)') 'WARNING: HYPERFINE atom ',i,' (',trim(atoms(i)), &
            '): database spin = ',expected(i),'; using spin = ',spins_used(i)
        endif
      enddo
    end subroutine validate_hyperfine_spins

    !
    subroutine input_quanta(w,field)
      !
      character(len=cl),intent(in) :: w
      type(quantaT),intent(inout)  :: field

      do while (trim(w)/="")
        !
        select case (w)
          !
        case("J")
          !
          call readf(field%jrot)
          !
        case("OMEGA")
          !
          call readf(field%omega)
          !
        case("V")
          !
          call readi(field%v)
          !
        case("LAMBDA")
          !
          call readi(field%ilambda)
          !if (nitems>2) call readi(field%ilambdaj)
          !
        case("STATE")
          !
          call readi(field%istate)
          !
        case("SIGMA")
          !
          call readf(field%sigma)
          !if (nitems>2) call readf(field%sigmaj)
          !
        case("SPIN")
          !
          call readf(field%spin)
          !
          !if (nitems>2) call readf(field%spinj)
          !
          !if (mod(nint(2.0_rk*field%spini+1.0_rk),2)==0.and.integer_spin) then
          !  call report("The multiplicity of j-s in J_lits are inconcistent with the SPIN of the field defined at:",.true.)
          !endif
          !
        end select
        !
        call readu(w)
        !
      enddo
      !
    end subroutine input_quanta

    !
    ! set some default values of diffferent fields based on the descritpion of the corresponding poten-s
    !
    subroutine set_field_refs(field,iref,jref,istate,jstate,iTag,jTag)
      !
      integer(ik),intent(in) :: iref,jref,istate,jstate
      character(len=cl),intent(in) :: iTag,jTag
      type(fieldT),pointer,intent(in)  :: field
      !
      field%iref = iref
      field%jref = jref
      field%istate = istate
      field%jstate = jstate
      field%iTag = iTag
      field%jTag = jTag
      if ( field%sigmai<bad_value+1 ) field%sigmai  = field%spini ! `sigma' should be irrelevant; but we define it to `spin'
      if ( field%sigmaj<bad_value+1 ) field%sigmaj  = field%spinj
      !
    end subroutine set_field_refs
    !

    subroutine transfer_field_quantum_numbers(src,dst)
      !
      type(fieldT),pointer,intent(in)  :: src
      type(fieldT),pointer,intent(out)  :: dst
      !
      dst%lambda= src%lambda
      dst%lambdaj= src%lambdaj
      dst%spini= src%spini
      dst%spinj= src%spinj
      dst%sigmai= src%sigmai
      dst%sigmaj= src%sigmaj
      dst%omegai= src%omegai
      dst%omegaj= src%omegaj
      dst%iomega= src%iomega
      dst%jomega= src%jomega
      dst%ix_lz_y= src%ix_lz_y
      dst%jx_lz_y= src%jx_lz_y
      !
    end subroutine transfer_field_quantum_numbers


    subroutine transfer_field_properties(src,dst)
      !
      type(fieldT),pointer,intent(in)  :: src
      type(fieldT),pointer,intent(out)  :: dst
      !
      integer(ik) :: Nparam,alloc
      !
      dst%lambda= src%lambda
      dst%lambdaj= src%lambdaj
      dst%spini= src%spini
      dst%spinj= src%spinj
      dst%sigmai= src%sigmai
      dst%sigmaj= src%sigmaj
      dst%omegai= src%omegai
      dst%omegaj= src%omegaj
      dst%iomega= src%iomega
      dst%jomega= src%jomega
      dst%ix_lz_y= src%ix_lz_y
      dst%jx_lz_y= src%jx_lz_y
      !
      dst%molpro= src%molpro
      !
      Nparam  = src%Nterms
      !
      if (Nparam>0) then 
         !
         ! Allocation of the grids
         !
         allocate(dst%value(Nparam),dst%forcename(Nparam),dst%grid(Nparam),dst%weight(Nparam),stat=alloc)
         call ArrayStart(trim(dst%type),alloc,Nparam,kind(dst%value))
         call ArrayStart(trim(dst%type),alloc,Nparam,kind(dst%grid))
         call ArrayStart(trim(dst%type),alloc,Nparam,kind(dst%weight))
         !
         allocate(dst%link(Nparam),stat=alloc)
         call ArrayStart(trim(dst%type),alloc,3*Nparam,ik)
         !
         allocate(dst%fit_range(Nparam),stat=alloc)
         call ArrayStart(trim(dst%type),alloc,Nparam,rk)
         !
         dst%value = src%value
         dst%forcename = src%forcename
         dst%grid = src%grid
         dst%weight = src%weight
         dst%link = src%link
         dst%fit_range = src%fit_range
         !
      else
         !
         write(out,"('transfer_field_properties  error: zero field length in src')")
         stop 'transfer_field_properties  error: zero field length in src'
         !
      endif
      !
    end subroutine transfer_field_properties
    !
    subroutine input_hfcc_field(hfcc_obj, iType, ierr)
      ! This subroutine is merged from all cases of hfcc in the old code.
      type(FieldListT), target, intent(inout) :: hfcc_obj
      integer(ik), intent(in) :: iType
      integer(ik), intent(out) :: ierr
      !
      ierr = 0
      hfcc_obj%num_field = hfcc_obj%num_field + 1
      iobject(iType) = iobject(iType) + 1
      !
      call reada(iTAG)
      call StateCheck(iTAG, iref)
      jref = iref
      !
      ! Find the corresponding potential.
      include_state = .false.
      loop_istate_hfcc : do istate = 1, Nestates
        do jstate = 1, Nestates
          if (iref == poten(istate)%iref .and. jref == poten(jstate)%iref) then
            include_state = .true.
            istate_ = istate
            jstate_ = jstate
            exit loop_istate_hfcc
          endif
        enddo
      enddo loop_istate_hfcc
      !
      ! Check whether this object has already been defined.
      do istate = 1, hfcc_obj%num_field - 1
        if (iref == hfcc_obj%field(istate)%iref .and. &
            jref == hfcc_obj%field(istate)%jref) then
          call report (trim(CLASSNAMES(iType))//" is repeated", .true.)
        endif
      enddo
      !
      if (.not. include_state) then
        hfcc_obj%num_field = hfcc_obj%num_field - 1
        iobject(iType) = iobject(iType) - 1
        do while (trim(w) /= "" .and. trim(w) /= "END")
          call read_line(eof, iut)
          if (eof) exit
          call readu(w)
        enddo
        ierr = 1
        return
      endif
      !
      field => hfcc_obj%field(hfcc_obj%num_field)
      !
      call set_field_refs(field, iref, jref, istate_, jstate_, iTAG, iTAG)
      field%class = trim(CLASSNAMES(iType))
      if (action%fitting) call report (trim(field%class)//" cannot appear after FITTING", .true.)
      !
    end subroutine input_hfcc_field
    !
    subroutine input_non_diagonal_field(Nobjects,iType,iobject,fields,ierr)
      !
      integer(ik),intent(in) :: iType,Nobjects
      integer(ik),intent(inout)  :: iobject
      integer(ik),intent(out) :: ierr
      type(FieldT),pointer :: fields(:)
      type(FieldT),pointer :: field
      character(len=cl)    :: iTAG,jTAG
      !
      integer(ik) :: iref,jref,istare,jstate,istate_,jstate_
      !
      ierr = 0
      !
      iobject = iobject + 1
      !
      call reada(iTAG)
      call StateCheck(iTAG,iref)
      jref = iref
      jTAG = iTAG
      !
      ! for nondiagonal terms
      if (nitems>2) call reada(jTAG)
      call StateCheck(jTAG,jref)
      !
      !if (jref==0) then 
      !  write(out,'("input: couplings/properties cannot be introduced before the potential ",a,a,a)') trim(CLASSNAMES(iType)),iTag,jTag
      !  call report (trim(CLASSNAMES(iType))//" should be moved after PECs",.true.)
      !endif
      !
      ! find the corresponding potential
      !
      include_state = .false.
      loop_istate_nd : do istate=1,Nestates
        if (iref==0.or.jref==0) exit loop_istate_nd
        do jstate=1,Nestates
          if (iref==poten(istate)%iref.and.jref==poten(jstate)%iref) then
            include_state = .true.
            istate_ = istate
            jstate_ = jstate
            exit loop_istate_nd
          endif
        enddo
      enddo loop_istate_nd
      !
      if (.not.include_state) then
        !write(out,"('The LAMBDA-Q term ',2i8,' is skipped')") iref,jref
        iobject = iobject - 1
        !call StateStop(jTAG)
        do while (trim(w)/="".and.trim(w)/="END")
          call read_line(eof,iut) ; if (eof) exit
          call readu(w)
        enddo
        ierr = 1
        return
      endif
      !
      field => fields(iobject)
      !
      ! Check if it was defined before
      do istate=1,iobject-1
        if ( iref==fields(istate)%iref.and.jref==fields(istate)%jref ) then
          call report (trim(CLASSNAMES(iType))//" is repeated",.true.)
        endif
      enddo
      !
      call set_field_refs(field,iref,jref,istate_,jstate_,iTAG,jTAG)
      !
      field%class = trim(CLASSNAMES(iType))
      !
      if (action%fitting) then
        if (trim(field%class)=='DIPOLE') then
          write(out,"('Warning: move DIPOLE before FITTING. This will become soon compulsory.')")
        else
          call report (trim(field%class)//" cannot appear after FITTING; move FITTING to the end of input",.true.)
        endif
      endif
      !
    end subroutine input_non_diagonal_field
    !
    function which_element(iref,jref,iclass,nobject,field,ierr) result(ielement)
      !
      integer(ik),intent(in) :: iref,jref,iclass
      integer(ik),intent(inout)  :: nobject(:)
      integer(ik),intent(out) :: ierr
      type(FieldT),pointer,intent(out) :: field
      !
      integer(ik) :: ielement,ifield,iobject_
      !
      ierr = 0
      ielement = 0
      !
      ! no need to match if the reference is undefined
      if (iref==0.or.jref==0) then
       ierr = 2
       return
      endif
      !
      do iobject_ =1,Nobjects
        !
        do ifield =1,nobject(iobject_)
          !
          select case (iclass)
          case (1)
            field => poten(ifield)
          case (2)
            field => spinorbit(ifield)
          case (3)
            field => l2(ifield)
          case (4)
            field => lxly(ifield)
          case (5)
            field => spinspin(ifield)
          case (6)
            field => spinspino(ifield)
          case (7)
            field => bobrot(ifield)
          case (8)
            field => spinrot(ifield)
          case (9)
            field => diabatic(ifield)
          case (10)
            field => lambdaopq(ifield)
          case (11)
            field => lambdap2q(ifield)
          case (12)
            field => lambdaq(ifield)
          case (13)
            field => nac(ifield)
          case (14)
            field => bobvib(ifield)
          case (15)
            field => lambdam(ifield)
          case (16)
            field => lambdan(ifield)
          case (17)
            field => spinorbit_eta(ifield)
          case (18)
            field => spinspin_theta(ifield)
          case (Nobjects-5)
            field => magnetrot(ifield)
          case (Nobjects-4)
            field => magnetictm(ifield)
          case (Nobjects-3)
            field => quadrupoletm(ifield)
          case (Nobjects-2)
            field => abinitio(ifield)
          case (Nobjects)
            field => dipoletm(ifield)
          case default
            print "(a,i0)", "which_element: iobject = ",iobj
            stop "which_element: illegal iobject"
          end select
          !
          if ( iref==field%iref.and.jref==field%jref ) then
            ielement = ifield
            return
          endif
          !
        enddo
      enddo
      !
      if (ielement==0) ierr = 2
      !
    end function which_element
    !
    ! remove "-x" from the field name, identify the parent object
    !
    function identify_parent_for_x(in_x)  result(out)
      !
      character(len=cl),intent(in) :: in_x
      character(len=cl)    :: out
      !
      select case (in_x)
        !
      case("SPIN-ORBIT-X","SPINORBIT-X","SPINORBIT","SPIN-ORBIT","SPIN-ORBIT-Z")
        !
        out = "SPINORBIT"
        !
      case("LX","L_+","L+","LPLUS")
        !
        out = "L+"
        !
      case("DIPOLE-X","DIPOLE","DIPOLE-MOMENT")
        !
        out = "DIPOLE"
        !
      case("MAGNETIC-X")
        !
        out = "MAGNETIC"
        !
      case("SPIN-ROT","SPIN-ROTATION")
        !
        out = "SPIN-ROT"
        !
      case("DIABATIC","DIABAT")
        !
        out = "DIABATIC"
        !
      case("LAMBDA-OPQ","LAMBDAOPQ","LAMBDA-O","LAMBDAO")
        !
        out = "LAMBDAOPQ"
        !
      case("LAMBDA-P2Q","LAMBDAP2Q","LAMBDA-P","LAMBDAP","LAMBDA-P4Q","LAMBDAP4Q")
        !
        out = "LAMBDAP2Q"
        !
      case("LAMBDA-Q","LAMBDAQ")
        !
        out = "LAMBDAQ"
        !
      case("LAMBDA-M","LAMBDAM","LAMBDA-MNOPQ","LAMBDAMNOPQ")
        !
        out = "LAMBDAM"
        !
      case("LAMBDA-N","LAMBDAN","LAMBDA-NOPQ","LAMBDANOPQ")
        !
        out = "LAMBDAN"
        !
      case("SPIN-ORBIT-ETA","SPINORBIT-ETA","SPIN-ORBIT-3")
        !
        out = "SPIN-ORBIT-ETA"
        !
      case("SPIN-SPIN-THETA","SPINSPIN-THETA","SPIN-SPIN-4")
        !
        out = "SPIN-SPIN-THETA"
        !
      case default
        !
        out = trim(in_x)
        !
      end select
      !
    end function identify_parent_for_x
    !
    recursive subroutine check_unique_obs_energies(nobs)
      !
      integer(ik),intent(in) :: nobs
      integer(ik)            :: iobs
      !
      do iobs=1,nobs-1
        if (nint(fitting%obs(nobs)%Jrot-fitting%obs(iobs)%Jrot)==0.and.&
            fitting%obs(nobs)%iparity ==fitting%obs(iobs)%iparity.and.&
            fitting%obs(nobs)%N ==fitting%obs(iobs)%N) then
          !
          fitting%obs(nobs)%N = fitting%obs(iobs)%N+1
          !
          ! We need to check if this N has not been used before by calling check_unique_obs_energies recursivly
          call check_unique_obs_energies(nobs)
        endif
      enddo
      !
    end  subroutine check_unique_obs_energies

    !
  end subroutine ReadInput

  !
  ! This basis set composition is for contr=VIB, State-Lambda-Sigma
  !
  subroutine define_quanta_bookkeeping(iverbose,jval,Nestates,Nlambdasigmas)
    !
    integer(ik),intent(in) :: iverbose
    real(rk),intent(in)    :: jval
    integer(ik),intent(in) :: nestates
    integer(ik),intent(out) :: Nlambdasigmas ! to count states with different lambda/sigma
    integer(ik) :: ilevel,itau,ilambda,nlevels,multi_max,imulti,istate,multi,alloc,taumax
    real(rk)    :: sigma,omega
    !
    if (iverbose>=4) call TimerStart('Define quanta')
    !
    ilevel = 0
    multi_max = 1
    !
    ! count states
    !
    do istate = 1,nestates
      !
      multi_max = max(poten(istate)%multi,multi_max)
      multi = poten(istate)%multi
      !
      taumax = 1
      if (poten(istate)%lambda==0) taumax = 0
      !
      do itau = 0,taumax
        ilambda = (-1)**itau*poten(istate)%lambda
        !
        sigma = -poten(istate)%spini
        do imulti = 1,multi
          !
          omega = real(ilambda,rk)+sigma
          !
          if (nint(2.0_rk*abs(omega))<=nint(2.0_rk*jval)) then
            ilevel = ilevel + 1
          endif
          sigma = sigma + 1.0_rk
          !
        enddo
        !
      enddo
      !
    enddo
    !
    nlevels = ilevel
    !
    if (allocated(iquanta2ilevel)) then
      deallocate(quanta)
      deallocate(iquanta2ilevel)
      call ArrayStop('quanta')
    endif
    !
    allocate(quanta(nlevels),stat=alloc)
    allocate(iquanta2ilevel(Nestates,0:1,multi_max),stat=alloc)
    call ArrayStart('quanta',alloc,size(iquanta2ilevel),kind(iquanta2ilevel))
    iquanta2ilevel = 1e4
    !
    ! the total number of the spin-lambda-electronic states
    !
    Nlambdasigmas = nlevels
    !
    if (iverbose>=4) write(out,'("The total number sigma/lambda states (size of the sigma-lambda submatrix) = ",i0)') Nlambdasigmas
    !
    ! assign quanta (rotation-spin-sigma)
    !
    ilevel = 0
    !
    if (iverbose>=4) write(out,'(/"Sigma-Lambda basis set:")')
    if (iverbose>=4) write(out,'("     i     jrot  state   spin    sigma lambda   omega")')
    !
    do istate = 1,nestates
      multi = poten(istate)%multi
      !
      taumax = 1
      if (poten(istate)%lambda==0) taumax = 0
      do itau = 0,taumax
        ilambda = (-1)**itau*poten(istate)%lambda
        !
        sigma = -poten(istate)%spini          !set sigma to -S (its most negative possible value
        if( sigma == -0.0_rk) sigma = +0.0_rk  !if sigma=0 use `positive signed' zero (for consistency across compilers)
        !
        do imulti = 1,multi
          !
          omega = real(ilambda,rk)+sigma
          !
          if (nint(2.0_rk*abs(omega))<=nint(2.0_rk*jval)) then
            !
            ilevel = ilevel + 1
            !
            quanta(ilevel)%spin = poten(istate)%spini
            quanta(ilevel)%istate = istate
            quanta(ilevel)%sigma = sigma
            quanta(ilevel)%imulti = multi
            quanta(ilevel)%ilambda = ilambda
            quanta(ilevel)%omega = real(ilambda,rk)+sigma
            iquanta2ilevel(istate,itau,imulti) = ilevel
            !
            ! print out quanta
            !
            if (iverbose>=4) write(out,'(i6,1x,f8.1,1x,i4,1x,f8.1,1x,f8.1,1x,i4,1x,f8.1,3x,a)') &
              ilevel,jval,istate,quanta(ilevel)%spin,sigma,ilambda,omega,trim(poten(istate)%name)
            !
          endif
          !
          sigma = sigma + 1.0_rk
          !
        enddo
        !
      enddo
    enddo
    !
    if (iverbose>=4) call TimerStop('Define quanta')
    !
  end subroutine define_quanta_bookkeeping
  !

  !
  !
  ! Book keeping for a reduced basis |Omega>=|Lambda>|Sigma> with Omega = Lambda + Sigma as main QN
  subroutine define_quanta_bookkeeping_Omega(iverbose,omega,Nestates,Nlambdasigmas)
    !
    integer(ik),intent(in) :: iverbose
    real(rk),intent(in)    :: omega
    integer(ik),intent(in) :: nestates
    integer(ik),intent(out) :: Nlambdasigmas ! to count states with different lambda/sigma
    integer(ik) :: ilevel,itau,ilambda,nlevels,multi_max,imulti,istate,multi,alloc,taumax,lambda_max,lambda_min
    real(rk)    :: sigma,omega_
    !
    if (iverbose>=4) call TimerStart('Define quanta')
    !
    ilevel = 0
    multi_max = 1
    lambda_max = 0
    lambda_min = 10000
    !
    do istate = 1,nestates
      !
      multi_max = max(poten(istate)%multi,multi_max)
      lambda_max = max(poten(istate)%lambda,lambda_max)
      lambda_min = min(poten(istate)%lambda,lambda_min)
      !
    enddo
    !
    ! count states
    !
    do istate = 1,nestates
      !
      multi_max = max(poten(istate)%multi,multi_max)
      multi = poten(istate)%multi
      !
      taumax = 1
      if (poten(istate)%lambda==0) taumax = 0
      !
      do itau = 0,taumax
        ilambda = (-1)**itau*poten(istate)%lambda
        !
        sigma = -poten(istate)%spini-1.0_rk
        do imulti = 1,multi
          !
          sigma = sigma + 1.0_rk
          omega_ = real(ilambda,rk)+sigma
          !
          if (nint(omega_-omega)/=0) cycle
          !
          ilevel = ilevel + 1
          !
        enddo
        !
      enddo
      !
    enddo
    !
    nlevels = ilevel
    !
    if (allocated(iquanta2ilevel)) then
      deallocate(quanta)
      deallocate(iquanta2ilevel)
      call ArrayStop('quanta')
    endif
    !
    allocate(quanta(nlevels),stat=alloc)
    allocate(iquanta2ilevel(Nestates,0:1,multi_max),stat=alloc)
    call ArrayStart('quanta',alloc,size(iquanta2ilevel),kind(iquanta2ilevel))
    iquanta2ilevel = 1e4
    !
    ! the total number of the spin-lambda-electronic states
    !
    Nlambdasigmas = nlevels
    !
    if (iverbose>=6) write(out,'("The total number sigma/lambda states (size of the sigma-lambda submatrix) = ",i0)') Nlambdasigmas
    !
    ! assign quanta (rotation-spin-sigma)
    !
    ilevel = 0
    !
    do istate = 1,nestates
      multi = poten(istate)%multi
      !
      taumax = 1
      if (poten(istate)%lambda==0) taumax = 0
      do itau = 0,taumax
        ilambda = (-1)**itau*poten(istate)%lambda
        !
        sigma = -poten(istate)%spini          !set sigma to -S (its most negative possible value
        if( sigma == -0.0_rk) sigma = +0.0_rk  !if sigma=0 use `positive signed' zero (for consistency across compilers)
        !
        sigma = sigma-1.0_rk
        !
        do imulti = 1,multi
          !
          sigma = sigma + 1.0_rk
          !
          omega_ = real(ilambda,rk)+sigma
          !
          !if (taumax==0.and.poten(istate)%parity%pm==-1) omega_ = - omega_
          !
          if (nint(omega_-omega)/=0) cycle
          !
          ilevel = ilevel + 1
          !
          quanta(ilevel)%spin = poten(istate)%spini
          quanta(ilevel)%istate = istate
          quanta(ilevel)%sigma = sigma
          quanta(ilevel)%imulti = multi
          quanta(ilevel)%ilambda = ilambda
          quanta(ilevel)%omega = real(ilambda,rk)+sigma
          quanta(ilevel)%name = trim(poten(istate)%name)
          iquanta2ilevel(istate,itau,imulti) = ilevel
          !
          ! print out quanta
          !
          if (iverbose>=4) write(out,'(i6,1x,i4,1x,f8.1,1x,f8.1,1x,i4,1x,f8.1,3x,a)') &
            ilevel,istate,quanta(ilevel)%spin,sigma,ilambda,omega,trim(poten(istate)%name)
          !
        enddo
        !
      enddo
    enddo
    !
    if (iverbose>=4) call TimerStop('Define quanta')
    !
  end subroutine define_quanta_bookkeeping_Omega

! if chemical symbols of the atoms are given in ATOMS gets from those masses and spins.
! if masses or spins are given explicitely, uses those values
  subroutine check_and_set_atomic_data(iverbose)
    use atomic_and_nuclear_data, only: print_atomic_and_nuclear_info, get_z, get_a, get_m, atomic_mass, &
                                       get_name_from_mass, nuclear_spin
    integer,intent(in) :: iverbose
    integer :: zi, ai, m
    real(kind=rk) m1_ref, m2_ref, nspin1_ref,nspin2_ref
    integer :: iselect ! flag use to identify four cases:
    ! iselect =1 => mass is given and atom symbol is given. The given mass is used, info on the atom printed.
    ! iselect =2 => mass is given and atom symbol NOT given. The given mass is used, info on the atom printed.
    ! iselect =3 => mass is NOT given and atom symbol given. Mass taken from database, info on the atom printed.
    ! iselect =4 => mass is NOT given and atom symbol NOT given. Error message printed.

    iselect = 0
    if( m1 >  0._rk .and. symbol1(1:9) /="Undefined") iselect = 1
    if( m1 >  0._rk .and. symbol1(1:9) =="Undefined") iselect = 2
    if( m1 <= 0._rk .and. symbol1(1:9) /="Undefined") iselect = 3
    if( m1 <= 0._rk .and. symbol1(1:9) =="Undefined") iselect = 4

    select case(iselect)
    case default ! it should never happen...
      if (iverbose>=4) write(out,'(a)') ' Error in subroutine check_and_set_atomic_data (m1): iselect = 0'

    case(1) !mass is given and atom symbol is given
      if (iverbose>=4) write(out,'(A)') 'Atom #1 specified as: '  // trim(symbol1)
      if (iverbose>=4) write(out,'(A)') 'Information from the internal database:'
      call print_atomic_and_nuclear_info(symbol1,iverbose,out)
      !    write(out,'(A)')
      if (iverbose>=4) write(out,'(A, F25.12,/)') 'Using the mass explicitely specified in the input, m1=', m1

    case(2) !mass is given and atom symbol NOT given
      call get_name_from_mass(m1, symbol1)
      if( symbol1(1:7) =='Unknown') then
        write(out,'(a)') 'The given mass could not be matched to any atom in the internal database.' &
          // ' Are you sure it is right?'
      else
        if (iverbose>=4) write(out,'(a)') 'The given mass is best-matched in the internal database by:'
        call print_atomic_and_nuclear_info(symbol1,iverbose)
        !    write(out,'(a)')
      endif
      if (iverbose>=4) write(out,'(A, F25.12,/)') 'Using the mass explicitely specified in the input, m1=', m1

    case(3) !mass is NOT given and atom symbol given
      if (iverbose>=4) write(out,'(A)') 'Atom #1 specified as: '  // trim(symbol1)
      if (iverbose>=4) write(out,'(A)') 'Information from the internal database:'
      call print_atomic_and_nuclear_info(symbol1,iverbose,out)
      if (iverbose>=4) write(out,'(A)')
      zi = get_z(symbol1) ; ai = get_a(symbol1) ; m  = get_m(symbol1)
      if( zi <= 0) then
        write(out,'(A)') 'Error: cannot use mass from internal database because: element unrecognized.'
        return
      endif

      if( ai >0   .and. m >= 0 ) m1_ref = atomic_mass(zi,ai,m)
      if( ai >0   .and. m <  0 ) m1_ref = atomic_mass(zi,ai)
      if( ai <= 0 .and. m >= 0 ) m1_ref = atomic_mass(zi,m=m)
      if( ai <= 0 .and. m  < 0 ) m1_ref = atomic_mass(zi)

      if( ai >0   .and. m >= 0 ) nspin1_ref = nuclear_spin(zi,ai,m)
      if( ai >0   .and. m <  0 ) nspin1_ref = nuclear_spin(zi,ai)
      if( ai <= 0 .and. m >= 0 ) nspin1_ref = nuclear_spin(zi,m=m)
      if( ai <= 0 .and. m  < 0 ) nspin1_ref = nuclear_spin(zi)

      if( m1_ref <= 0._rk) then
        write(out,'(A)') 'Error: cannot use mass from internal database because: element not found.'
!          write(out,'(A)') 'Possibly radioactive with a half-life < 1 hour.'
        return
      endif
      !
      if( nspin1_ref < 0._rk) then
        write(out,'(A)') 'Error: cannot use nspin1 from internal database because: element not found.'
        stop 'Error: cannot use nspin1 from internal database because: element not found.'
      endif
      !
      if (nspin1>=0._rk.and.abs(nspin1_ref-nspin1)>small_) then
        write(out,'(a,2f9.2)') 'nspin1 in input does not agree with the value from the atomic data', nspin1,nspin1_ref
        stop 'nspin1 in input does not agree with the value from the atomic data'
      endif
      !
      nspin1 = nspin1_ref
      !
      m1 = m1_ref
      if (iverbose>=4) write(out,'(A,F25.12,/)') 'Using the following mass m1 = ', m1
      !
    case(4) ! mass is NOT given and atom symbol NOT given
      return ! do nothing, error message triggered later
    end select

    ! same thing for atom2 (duplicated code, for now).
    iselect = 0
    if( m2 >  0._rk .and. symbol2(1:9) /="Undefined") iselect = 1
    if( m2 >  0._rk .and. symbol2(1:9) =="Undefined") iselect = 2
    if( m2 <= 0._rk .and. symbol2(1:9) /="Undefined") iselect = 3
    if( m2 <= 0._rk .and. symbol2(1:9) =="Undefined") iselect = 4

    select case(iselect)
    case default ! it should never happen...
      if (iverbose>=4) write(out,'(a)') ' Error in subroutine check_and_set_atomic_data (m2): iselect = 0'

    case(1) !mass is given and atom symbol is given
      if (iverbose>=4) write(out,'(A)') 'Atom #2 specified as: '  // trim(symbol2)
      if (iverbose>=4) write(out,'(A)') 'Information from the internal database:'
      call print_atomic_and_nuclear_info(symbol2,iverbose,out)
      !  write(out,'(A)')
      if (iverbose>=4) write(out,'(A, F25.12,/)') 'Using the mass explicitely specified in the input, m2=', m2

    case(2) !mass is given and atom symbol NOT given
      call get_name_from_mass(m2, symbol2)
      if( symbol2(1:7) =='Unknown') then
        if (iverbose>=4) write(out,'(a)') 'The given mass could not be matched to any atom in the internal database.' &
          // ' Are you sure it is right?'
      else
        if (iverbose>=4) write(out,'(a)') 'The given mass is best-matched in the internal database by:'
        call print_atomic_and_nuclear_info(symbol2,iverbose)
        !           write(out,'(a)')
      endif
      if (iverbose>=4) write(out,'(A, F25.12,/)') 'Using the mass explicitely specified in the input, m2=', m2

    case(3) !mass is NOT given and atom symbol given
      if (iverbose>=4) write(out,'(A)') 'Atom #2 specified as: '  // trim(symbol2)
      if (iverbose>=4) write(out,'(A)') 'Information from the internal database:'
      call print_atomic_and_nuclear_info(symbol2,iverbose,out)
      if (iverbose>=4) write(out,'(A)')
      zi = get_z(symbol2) ; ai = get_a(symbol2) ; m  = get_m(symbol2)
      if( zi <= 0) then
        write(out,'(A)') 'Error: cannot use mass from internal database because: element unrecognized.'
        return
      endif

      if( ai >0   .and. m >= 0 ) m2_ref = atomic_mass(zi,ai,m)
      if( ai >0   .and. m <  0 ) m2_ref = atomic_mass(zi,ai)
      if( ai <= 0 .and. m >= 0 ) m2_ref = atomic_mass(zi,m=m)
      if( ai <= 0 .and. m  < 0 ) m2_ref = atomic_mass(zi)

      if( ai >0   .and. m >= 0 ) nspin2_ref = nuclear_spin(zi,ai,m)
      if( ai >0   .and. m <  0 ) nspin2_ref = nuclear_spin(zi,ai)
      if( ai <= 0 .and. m >= 0 ) nspin2_ref = nuclear_spin(zi,m=m)
      if( ai <= 0 .and. m  < 0 ) nspin2_ref = nuclear_spin(zi)

      if( m2_ref <= 0._rk) then
        if (iverbose>=4) write(out,'(A)') 'Error: cannot use mass from internal database because: element not found.'
!          write(out,'(A)') 'Possibly radioactive with a half-life < 1 hour.'
        return
      endif
      !
      if( nspin2_ref < 0._rk) then
        write(out,'(A)') 'Error: cannot use nspin2 from internal database because: element not found.'
        stop 'Error: cannot use nspin2 from internal database because: element not found.'
      endif
      !
      if (nspin2>=0._rk.and.abs(nspin2_ref-nspin2)>small_) then
        write(out,'(a,2f9.2)') 'nspin2 in input does not agree with the value from the atomic data', nspin2,nspin2_ref
        stop 'nspin2 in input does not agree with the value from the atomic data'
      endif
      !
      nspin2 = nspin2_ref
      !
      m2 = m2_ref
      if (iverbose>=4) write(out,'(A,F25.12,/)') 'Using the following mass m2 = ', m2
      !
    case(4) ! mass is NOT given and atom symbol NOT given
      return ! do nothing, error message triggered later
    end select
    !
    ! For intensity calculations we can use nspin to define the nuclear spin degeneracy g_ns, if undefined
    if (action%intensity) then
      !
      if (intensity%gns(1)<0) then
        !
        call define_gns_factor(nspin1,nspin2)
        !
      endif
      !
    endif
    !
    !
  end subroutine  check_and_set_atomic_data
!
  subroutine define_gns_factor(nspin1,nspin2)
    !
    real(rk),intent(in) :: nspin1,nspin2
    real(rk)            :: gns_a,gns_b
    !
    if ( ( m1>0.and.abs(m1-m2)<small_ ).or.( trim(symbol1)/="Undefined".and.trim(symbol1)==trim(symbol2) ) ) then
      !
      gns_a = 0.5_rk*((2.0_rk*Nspin1+1.0_rk)**2+(2.0_rk*Nspin1+1.0_rk))
      gns_b = 0.5_rk*((2.0_rk*Nspin1+1.0_rk)**2-(2.0_rk*Nspin1+1.0_rk))
      !
      if (mod(nint(2.0*Nspin1),2)==1) then
        !
        intensity%gns(1:2) = gns_b
        intensity%gns(3:4) = gns_a
        !
      else
        !
        intensity%gns(1:2) = gns_a
        intensity%gns(3:4) = gns_b
        !
      endif
      !
    else
      !
      intensity%gns(1:2) = (2.0_rk*Nspin1+1.0_rk)*(2.0_rk*Nspin2+1.0_rk)
      !
    endif
    !
  end subroutine define_gns_factor

  subroutine map_fields_onto_grid(iverbose)
    !
    use functions,only : define_fanalytic_field
    !
    character(len=130)     :: my_fmt  !text variable containing formats for reads/writes
    !
    integer(ik),intent(in) :: iverbose
    !
    integer(ik)             :: ngrid,alloc,j,nsub,Nmax,iterm,nterms,i,ipotmin,istate,jstate
    integer(ik)             :: ifterm,iobject,ifield,iabi,inac
    real(rk)                :: rmin, rmax, re, alpha, h,sc,h12,scale,check_ai, r_cross
    real(rk),allocatable    :: f(:)
    !
    integer(ik)             :: np   ! tmp variable for extrapolation
    real(kind=rk)       :: x1, x2, y1, y2, aa, bb ! tmp variables used for extrapolation
    !
    real(rk),allocatable    :: spline_wk_vec(:) ! working vector needed for spline interpolation
    real(rk),allocatable    :: spline_wk_vec_B(:) ! working vector needed for spline interpolation
    real(rk),allocatable    :: spline_wk_vec_C(:) ! working vector needed for spline interpolation
    real(rk),allocatable    :: spline_wk_vec_D(:) ! working vector needed for spline interpolation
    real(rk),allocatable    :: spline_wk_vec_E(:) ! working vector needed for spline interpolation
    real(rk),allocatable    :: spline_wk_vec_F(:) ! working vector needed for spline interpolation
    real(rk),allocatable    :: xx(:), yy(:), ww(:)! tmp vectors for extrapolation
    type(linkT),allocatable :: link_(:) ! tmp link values for extrapolation
    type(rangeT),pointer  :: frange_(:) ! tmp range for extrapolation
    character(len=cl),allocatable :: forcename_(:)   ! tmp forcename
    real(rk) :: yp1, ypn, Vtop, beta, vmin, DeltaR,V1,V2
    integer(ik) :: N1,N2
    !
    type(fieldT),pointer      :: field
    !
    procedure (fanalytic_fieldT),pointer :: function_V1 => null()
    procedure (fanalytic_fieldT),pointer :: function_V2 => null()
    procedure (fanalytic_fieldT),pointer :: function_beta => null()
    !
    ngrid = grid%npoints
    !
    if (allocated(r)) then
      deallocate(r,z,d2dr,r2sc)
      call ArrayStop('r-field')
    endif
    !
    !
    if (associated(grid%r)) then
      deallocate(grid%r)
      call ArrayStop('grid%r')
    endif
    !
    allocate(r(ngrid),z(ngrid),f(ngrid),d2dr(ngrid),r2sc(ngrid),grid%r(ngrid),stat=alloc)
    call ArrayStart('grid%r',alloc,ngrid,kind(grid%r))
    call ArrayStart('r-field',alloc,ngrid,kind(r))
    call ArrayStart('f-field',alloc,ngrid,kind(f))
    call ArrayStart('r-field',alloc,ngrid,kind(z))
    call ArrayStart('r-field',alloc,ngrid,kind(d2dr))
    call ArrayStart('r-field',alloc,ngrid,kind(r2sc))
    !
    rmin = grid%rmin
    rmax = grid%rmax
    !
    nsub = grid%nsub
    alpha = grid%alpha
    re = grid%re
    !
    ! mapping grid
    !
    call check_and_set_atomic_data(iverbose)
    ! check masses make sense
    if( m1 <= 0._rk .or. m2 <= 0._rk) then
      write(out, '(A,2F20.8)') 'Illegal value for masses! m1, m2= ', m1, m2
      write(out, '(A)') 'Masses for the two atoms should be specified with a line of the type: '
      write(out, '(A)') 'MASSES 12.00000000 15.99491461957'
      write(out, '(A)') 'Alternatively, specify the atoms with a line of the type: '
      write(out, '(A)') 'ATOMS C-12 O-16'
      stop
    endif
    !
    ! reduced mass in amu (i.e., Daltons)
    !
    amass = m1*m2/(m1+m2)
    !
    if (iverbose>=4) write(out, '(a,G25.15,5x,a)'  ) 'Reduced mass is ', amass,  'atomic mass units (Daltons)'
    if (iverbose>=4) write(out, '(a,G25.15,5x,a,/)') 'Reduced mass is ', amass*umatoau, 'atomic units (electron masses)'
    !
    scale = amass/aston
    !
    if (iverbose>=4) call TimerStart('Define grid')
    !
    call gridred(nsub,alpha,re,ngrid,rmin,rmax,h,r,z,f,iverbose)
    !
    grid%r = r
    !
    if (iverbose>=4) call TimerStop('Define grid')
    !
    hstep = h
    !
    h12 = 12.0_rk*h**2
    sc  = h12*scale
    !
    ! For uniformly spaced grid z(j)= 1 ; f(j) = 0
    do j = 1, ngrid
      r2sc(j)= scale*r(j)*r(j)
      d2dr(j) = 30.0_rk*z(j)*z(j) - h12*f(j)
    enddo
    !
    deallocate(f)
    call ArrayStop('f-field')
    !
    ! generate grid-representaion for the all type of of the hamiltonian fields
    !
    if (iverbose>=4) call TimerStart('Grid representaions')
    !
    if (iverbose>=3) write(out,'("Generate a grid representation for all Hamiltonian terms")')
    !
    ! in case of fitting we will need this object to store the parameters to refine
    !
    if (action%fitting) then
      !
      ifterm = 0
      !
    endif
    !
    call update_linked_fields
    !
    object_loop: do iobject = 1,Nobjects
      !
      Nmax = fieldmap(iobject)%Nfields
      !
      ! each field type consists of Nmax terms
      !
      do iterm = 1,Nmax
        !
        select case (iobject)
        case (1)
          field => poten(iterm)
        case (2)
          field => spinorbit(iterm)
        case (3)
          field => l2(iterm)
        case (4)
          field => lxly(iterm)
        case (5)
          field => spinspin(iterm)
        case (6)
          field => spinspino(iterm)
        case (7)
          field => bobrot(iterm)
        case (8)
          field => spinrot(iterm)
        case (9)
          field => diabatic(iterm)
        case (10)
          field => lambdaopq(iterm)
        case (11)
          field => lambdap2q(iterm)
        case (12)
          field => lambdaq(iterm)
        case (13)
          field => nac(iterm)
        case (14)
          field => bobvib(iterm)
        case (15)
          field => lambdam(iterm)
        case (16)
          field => lambdan(iterm)
        case (17)
          field => spinorbit_eta(iterm)
        case (18)
          field => spinspin_theta(iterm)
        case (21, 22, 23, 24, 25, 26, 27, 28)
          field => hfcc1(iobject - 20)%field(iterm)
        case (31, 32, 33, 34, 35, 36, 37, 38)
          field => hfcc2(iobject - 30)%field(iterm)
        case (41, 42)
          field => hfcc12(iobject - 40)%field(iterm)
        case (Nobjects-5)
          field => magnetrot(iterm)
        case (Nobjects-4)
          field => magnetictm(iterm)
        case (Nobjects-3)
          field => quadrupoletm(iterm)
        case (Nobjects-2)
          field => abinitio(iterm)
        case (Nobjects-1)
          cycle
        case (Nobjects)
          field => dipoletm(iterm)
        case default
          print "(a,i0)", "iobject = ",iobject
          stop "illegal iobject  "
        end select
        !
        if (.not.gridvalue_allocated) then
          !
          allocate(field%gridvalue(ngrid),stat=alloc)
          call ArrayStart(trim(field%type),alloc,ngrid,kind(field%gridvalue))
          !
        endif
        !
        select case(trim(field%type))
          !
        case("GRID")
          !
          nterms = field%Nterms
          N1 = 0
          N2 = 0
          if (field%grid(1) > rmin) N1 = 20
          if (field%grid(nterms) < rmax) N2 = 20
          !
          allocate(xx(nterms+N1+N2), yy(nterms+N1+N2), stat=alloc)
          call ArrayStart('extrap_tmp',alloc,size(xx),kind(xx))
          call ArrayStart('extrap_tmp',alloc,size(yy),kind(yy))
          xx = 0._rk
          yy = 0._rk
          !
          do i=1, nterms
            xx(N1+i) = field%grid(i)
            yy(N1+i) = field%value(i)
          enddo
          !
          ! Lorenzo Lodi, 13 February 2014
          ! This section will add extrapolated points at short and long bond lengths
          ! for tabulated `GRID' functions
          ! Recomputed dynamically on temporary arrays (xx, yy) so guide points update
          ! smoothly during fitting without mutating field%grid / field%value in-place.
          if (N1 > 0) then
            if (iverbose>=4 .and. .not.gridvalue_allocated) &
              write(out, '(/,A)') 'Extrapolating at short bond length curve ' // trim(field%name) // &
              ' (class ' // trim(field%class) // ')'
            np = N1
            x1 = field%grid(1) ; y1 = field%value(1)
            x2 = field%grid(2) ; y2 = field%value(2)
            do i=1, np
              xx(i) = rmin + (field%grid(1)-rmin)*real(i-2,rk) / real(np-1, rk)
            enddo
            select case(field%class)
            case ("POTEN")
              if (iverbose>=4 .and. .not.gridvalue_allocated) &
                write(out, '(A, I20)') 'Using A + B/r extrapolation; points added = ', np
              bb = -x1*x2*(y1-y2)/(x1-x2)
              aa = y1 - bb/x1
              do i=1, np
                yy(i) = aa + bb/xx(i)
              enddo
            case ("DIPOLE")
              if (iverbose>=4 .and. .not.gridvalue_allocated) &
                write(out, '(A, I20)') 'Using A*r + B*r^2 extrapolation; points added = ', np
              bb = (x2*y1 - x1*y2) / (x1*x2 *(x1-x2))
              aa = (-bb*x1**2 + y1) / x1
              do i=1, np
                yy(i) = aa*xx(i) + bb*xx(i)**2
              enddo
            case default
              if (iverbose>=4 .and. .not.gridvalue_allocated) &
                write(out, '(A, I20)') 'Using linear extrapolation; points added = ', np
              do i=1, np
                yy(i) = y1 + (xx(i)-x1) * (y1-y2)/(x1-x2)
              enddo
            end select
          endif
          !
          if (N2 > 0) then
            if (iverbose>=4 .and. .not.gridvalue_allocated) &
              write(out, '(/,A)') 'Extrapolating at long bond length curve ' // trim(field%name) // &
              ' (class ' // trim(field%class) // ')'
            np = N2
            x1 = field%grid(nterms-1) ; y1 = field%value(nterms-1)
            x2 = field%grid(nterms)   ; y2 = field%value(nterms)
            do i=1, np
              xx(N1+nterms+i) = field%grid(nterms) + (rmax-field%grid(nterms))*real(i,rk) / real(np-1, rk)
            enddo
            select case(field%class)
            case ("POTEN")
              if (iverbose>=4 .and. .not.gridvalue_allocated) &
                write(out, '(A, I20)') 'Using De + A/r^6 extrapolation; points added = ', np
              bb = (x1*x2)**6 * (y2-y1) / (x1**6 - x2**6)
              aa = y1 - bb/x1**6
              do i=N1+nterms+1, N1+nterms+np
                yy(i) = aa + bb / xx(i)**6
              enddo
            case ("DIPOLE")
              if (iverbose>=4 .and. .not.gridvalue_allocated) &
                write(out, '(A, I20)') 'Using A/r^2 + B/r^3 extrapolation; points added = ', np
              bb = x1*x2*(x1**2 * y1 - x2**2 * y2)/(x2-x1)
              aa = (y1*x1**3 - bb)/x1
              do i=N1+nterms+1, N1+nterms+np
                yy(i) = aa/xx(i)**2 + bb / xx(i)**3
              enddo
            case default
              if (iverbose>=4 .and. .not.gridvalue_allocated) &
                write(out, '(A, I20)') 'Using linear extrapolation; points added = ', np
              do i=N1+nterms+1, N1+nterms+np
                yy(i) = y1 + (xx(i)-x1) * (y1-y2)/(x1-x2)
              enddo
            end select
          endif
          !
          nterms = nterms + N1 + N2
          !
          ! build spline interpolant
          select case (field%interpolation_type)
            !
          case default
            write(out,"(a)") "Unrecognized interpolation type ", field%interpolation_type
            stop "illegal iobject"
            ! -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- .
          case("CUBICSPLINES")  ! cubic natural spline
            !
            if (iverbose>=6) write(out, '(A, I20)') 'Interpolating with cubic natural splines'
            allocate(spline_wk_vec(nterms),stat=alloc)
            call ArrayStart('spline_wk_vec-field',alloc,ngrid,kind(spline_wk_vec))
            !
            yp1= 0._rk ; ypn =0._rk  ! 1nd derivatives at the first and last point (ignored)
            call spline(xx,yy,nterms,yp1,ypn,spline_wk_vec)
            !
            !$omp parallel do private(i) schedule(guided)
            do i=1,ngrid
              ! evaluate spline interpolant
              call splint(xx,yy,spline_wk_vec,nterms,r(i),field%gridvalue(i))
            enddo
            !$omp end parallel do
            !
            deallocate(spline_wk_vec)
            call ArrayStop('spline_wk_vec-field')
            !
            ! -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- .
          case("QUINTICSPLINES")  ! quintic spline
            !
            if (iverbose>=6) write(out, '(A, I20)') 'Interpolating with quintic splines'
            allocate(spline_wk_vec_B(nterms),stat=alloc); call ArrayStart('spline_wk_vec_B',alloc,nterms,kind(spline_wk_vec))
            allocate(spline_wk_vec_C(nterms),stat=alloc); call ArrayStart('spline_wk_vec_C',alloc,nterms,kind(spline_wk_vec))
            allocate(spline_wk_vec_D(nterms),stat=alloc); call ArrayStart('spline_wk_vec_D',alloc,nterms,kind(spline_wk_vec))
            allocate(spline_wk_vec_E(nterms),stat=alloc); call ArrayStart('spline_wk_vec_E',alloc,nterms,kind(spline_wk_vec))
            allocate(spline_wk_vec_F(nterms),stat=alloc); call ArrayStart('spline_wk_vec_F',alloc,nterms,kind(spline_wk_vec))
            !
            call QUINAT(nterms,xx,yy, spline_wk_vec_B, spline_wk_vec_C, &
                        spline_wk_vec_D, spline_wk_vec_E, spline_wk_vec_F)
            !
            !$omp parallel do private(i) schedule(guided)
            do i=1,ngrid    ! evaluate spline interpolant
              call splint_quint(xx,yy,nterms,r(i),field%gridvalue(i), spline_wk_vec_B, &
                                spline_wk_vec_C, spline_wk_vec_D, spline_wk_vec_E, spline_wk_vec_F)
            enddo
            !$omp end parallel do
            !
            deallocate(spline_wk_vec_B) ; call ArrayStop('spline_wk_vec_B')
            deallocate(spline_wk_vec_C) ; call ArrayStop('spline_wk_vec_C')
            deallocate(spline_wk_vec_D) ; call ArrayStop('spline_wk_vec_D')
            deallocate(spline_wk_vec_E) ; call ArrayStop('spline_wk_vec_E')
            deallocate(spline_wk_vec_F) ; call ArrayStop('spline_wk_vec_F')
            ! -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- . -- .
            !
          end select
          !
          deallocate(xx, yy)
          call ArrayStop('extrap_tmp')
          nterms = field%Nterms
          !
          ! for dummy fields not used in fittings
          !j
        case("DUMMY")
          !
          nterms = field%Nterms
          field%gridvalue = 0._rk
          !
        case("NAC")
          !
          nterms = field%Nterms
          field%gridvalue = 0._rk
          !
        case("COUPLED-PEC","COUPLED-TRANSIT-BETA")
          !
          call define_complex_analytic_field(field%type,field%fanalytic_field,field%sub_type,field%Nsub_terms)
          !
          !$omp parallel do private(i) schedule(guided)
          do i=1,ngrid
            !
            field%gridvalue(i) = field%fanalytic_field(r(i),field%value)
            !
          enddo
          !$omp end parallel do
          !
          ! Diabatic 2x2 representation with the coupling defined as 1/2 tan(2 beta) (V1-V2)
          !
        case("COUPLED-PEC-BETA")
          !
          call define_complex_analytic_field(field%type,field%fanalytic_field,field%sub_type,field%Nsub_terms)
          !
          call define_fanalytic_field(field%sub_type(1),function_V1)
          call define_fanalytic_field(field%sub_type(2),function_V2)
          !call define_fanalytic_field(field%sub_type(3),function_beta)
          !
          N1 =field%Nsub_terms(1)
          N2 =field%Nsub_terms(2)
          !
          ! find a crossing point between two PECS required for diabatic cases
          ! and add it to the second parameter of the beta functionm if it was found < rmax
          !
          field%value(N1+N2+2) = find_crossing_point_of_PECs(field%value(1:N1),field%value(N1+1:N1+N2),function_V1,function_V2)
          !
          !$omp parallel do private(i) schedule(guided)
          do i=1,ngrid
            !
            field%gridvalue(i) = field%fanalytic_field(r(i),field%value)
            !
          enddo
          !$omp end parallel do
          !
          !
        case("COUPLED-DIABATIC")
          !
          call define_fanalytic_field(field%type,field%fanalytic_field)
          !
          call define_fanalytic_field(field%sub_type(1),function_beta)
          !
          call define_fanalytic_field(poten(field%iref)%type,function_V1)
          call define_fanalytic_field(poten(field%jref)%type,function_V2)
          !
          ! find a crossing point between two PECS required for diabatic cases
          !
          field%value(2) = find_crossing_point_of_PECs(poten(field%iref)%value,poten(field%jref)%value,function_V1,function_V2)
          !
          !$omp parallel do private(i,beta,V1,V2) schedule(guided)
          do i=1,ngrid
            !
            beta = function_beta(r(i),field%value)
            !
            V1 =  function_V1(r(i),poten(field%iref)%value)
            V2 =  function_V2(r(i),poten(field%jref)%value)
            !
            ! VD = 0.5*tan(2*gamma)*(V2-V1)
            !
            if (abs(beta-pi*0.25_rk)>sqrt(small_)) then
              !
              field%gridvalue(i) = 0.5_rk*tan(2.0_rk*beta)*(V2-V1)
              !
            else
              !
              field%gridvalue(i) = field%gridvalue(i-1)
              !
            endif
            !
          enddo
          !$omp end parallel do
          !
        case default
          !
          call define_fanalytic_field(field%type,field%fanalytic_field)
          !
          ! find a crossing point between two PECS required for diabatic cases
          !
          if (field%class=="DIABATIC".and.&
              ((trim(field%type)=="LORENTZ").or.(trim(field%type)=="DIABATIC_LORENTZ_TWO_EMOS"))) then
            !
            ! assuming that the second parameter in analytic diabaric field values is always the crossing-point
            !
            call define_fanalytic_field(poten(field%iref)%type,function_V1)
            call define_fanalytic_field(poten(field%jref)%type,function_V2)
            !
            ! find a crossing point between two PECS required for diabatic cases
            !
            r_cross = find_crossing_point_of_PECs(poten(field%iref)%value,poten(field%jref)%value,function_V1,function_V2)
            !
            if (r_cross<rmax-sqrt(small_)) then
              !
              field%value(2) = r_cross
              !
            endif
            !
          endif
          !
          !$omp parallel do private(i) schedule(guided)
          do i=1,ngrid
            !
            field%gridvalue(i) = field%fanalytic_field(r(i),field%value)
            !
          enddo
          !$omp end parallel do
          !
        end select
        !
        ! counting the total number of parameters when the fitting is on
        !
        field%gridvalue =  field%gridvalue*field%factor
        !
      enddo
      !
    enddo object_loop
    !
    ! change the status of  gridvalue_allocated to true (allocated)
    ! to prevent reallocation next time this subroutine is called (e.g. from the refinement)
    gridvalue_allocated = .true.
    !
    ! Now morph the objects by applying the morphing function to the corresponding ab initio field if neccessary
    !
    ifield = 0

    object_loop2: do iobject = 1,Nobjects
      !
      Nmax = fieldmap(iobject)%Nfields
      !
      ! each field type consists of Nmax terms
      !
      do iterm = 1,Nmax
        !
        select case (iobject)
        case (1)
          field => poten(iterm)
        case (2)
          field => spinorbit(iterm)
        case (3)
          field => l2(iterm)
        case (4)
          field => lxly(iterm)
        case (5)
          field => spinspin(iterm)
        case (6)
          field => spinspino(iterm)
        case (7)
          field => bobrot(iterm)
        case (8)
          field => spinrot(iterm)
        case (9)
          field => diabatic(iterm)
          !
          ! For NACs, construct the second-order kinetic matrix K_ab = sum_k W_ak * W_bk (diagonal DBOCs and
          ! N >= 3 off-diagonal terms) when not given explicitly as diabatic fields in input
          if (trim(field%type)=="NAC") then
            !
            field%gridvalue = 0._rk
            if ( field%iref==field%jref ) then
              do iNAC = 1,Nnac
                if ( nac(iNAC)%iref==field%iref .or. nac(iNAC)%jref==field%iref ) then
                  field%gridvalue = field%gridvalue + (1.0_rk/scale)*nac(iNAC)%gridvalue**2
                endif
              enddo
            else
              do iNAC = 1,Nnac
                do j = 1,Nnac
                  if ( nac(iNAC)%iref==field%iref .and. nac(j)%iref==field%jref .and. &
                       nac(iNAC)%jref==nac(j)%jref ) then
                    field%gridvalue = field%gridvalue + (1.0_rk/scale)*nac(iNAC)%gridvalue*nac(j)%gridvalue
                  elseif ( nac(iNAC)%iref==field%iref .and. nac(j)%jref==field%jref .and. &
                           nac(iNAC)%jref==nac(j)%iref ) then
                    field%gridvalue = field%gridvalue - (1.0_rk/scale)*nac(iNAC)%gridvalue*nac(j)%gridvalue
                  elseif ( nac(iNAC)%jref==field%iref .and. nac(j)%iref==field%jref .and. &
                           nac(iNAC)%iref==nac(j)%jref ) then
                    field%gridvalue = field%gridvalue - (1.0_rk/scale)*nac(iNAC)%gridvalue*nac(j)%gridvalue
                  elseif ( nac(iNAC)%jref==field%iref .and. nac(j)%jref==field%jref .and. &
                           nac(iNAC)%iref==nac(j)%iref ) then
                    field%gridvalue = field%gridvalue + (1.0_rk/scale)*nac(iNAC)%gridvalue*nac(j)%gridvalue
                  endif
                enddo
              enddo
            endif
            !
          endif
          !
        case (10)
          field => lambdaopq(iterm)
        case (11)
          field => lambdap2q(iterm)
        case (12)
          field => lambdaq(iterm)
        case (13)
          field => nac(iterm)
        case (14)
          field => bobvib(iterm)
        case (15)
          field => lambdam(iterm)
        case (16)
          field => lambdan(iterm)
        case (17)
          field => spinorbit_eta(iterm)
        case (18)
          field => spinspin_theta(iterm)
        case (21, 22, 23, 24, 25, 26, 27, 28)
          field => hfcc1(iobject - 20)%field(iterm)
        case (31, 32, 33, 34, 35, 36, 37, 38)
          field => hfcc2(iobject - 30)%field(iterm)
        case (41, 42)
          field => hfcc12(iobject - 40)%field(iterm)
        case (Nobjects-5)
          field => magnetrot(iterm)
        case (Nobjects-4)
          field => magnetictm(iterm)
        case (Nobjects-3)
          field => quadrupoletm(iterm)
        case (Nobjects-2)
          field => abinitio(iterm)
        case (Nobjects-1)
          !
          ! no morphing for Brot
          cycle
          !
        case (Nobjects)
          field => dipoletm(iterm)
        case default
          print "(a,i0)", "iobject = ",iobject
          stop "illegal iobject  "
        end select
        !
        ifield = ifield + 1
        !
        ! Shift values up or down by specified constant value
        if (field%adjust) then
          field%gridvalue = field%gridvalue + field%adjust_val
        endif
        !
        ! Introduce morphing (not for abinitio)
        !
        if (field%morphing.and.iobject/=Nobjects-2) then
          !
          ! check if ai field was defined
          !
          iabi = field%iabi
          !
          check_ai = sum((abinitio(iabi)%gridvalue)**2)
          !
          if (check_ai<small_) then
            !
            write(out,"('Error: Corresponding ab initio field is undefined or zero when using MORPHING ',a)") trim(field%name)
            stop 'ab initio field is undefined while using MORPHING'
            !
          endif
          !
          field%gridvalue = field%gridvalue*abinitio(iabi)%gridvalue
          !
        endif
        !
        ! Generate weights if an Analytic expression is given
        !
        if (trim(field%weighting%wtype)=="PS1997") then
          !
          istate = field%istate
          if (istate < 1 .or. istate > Nestates) istate = field%iref
          beta = field%weighting%alpha
          Vtop = field%weighting%Vtop
          !imin = (field%grid(1)-rmin) / real( np-1, rk)
          Vmin = minval(poten(istate)%gridvalue(:))
          !
          DeltaR = (rmax-rmin)/real(ngrid-1,rk)
          !
          do i=1,field%Nterms
            !
            np = nint(( field%grid(i) - rmin )/ DeltaR)
            !
            np = max(min(ngrid,np),1)
            !
            field%weight(i) = ( tanh(-beta*( poten(istate)%gridvalue(np) - Vmin - Vtop ) ) &
                               +1.000020000200002_rk )/2.000020000200002_rk
            !
          enddo
          !
        endif
        !
        !
        ! transform from the MOLRPO to Duo representation
        !
        if (field%molpro) then
          !
          if (iverbose>=4) then
            write(out,'(/,a)') 'Transforming '//trim(field%class)//' '//trim(field%name)//&
              ' from MOLPRO (Cartesian) to Duo (Spherical)'
            write(out,'(a)') '  Cartesian (complex):'
            write(out,'(a,t20,i4,1x,t30,i4)') '  |Lambda|:',field%lambda,field%lambdaj
            if (iobject==2) write(out,'(a,t18,f8.1,t28,f8.1)') '  Sigma:',field%sigmai,field%sigmaj
            write(out,'(a,t20,i4,a,t30,i4,a)') '  <a|Lz|b>:',field%ix_lz_y,'i',field%jx_lz_y,'i'
            write(out,'(a,t18,f8.1,a,f8.1,a)') '  factor',real(field%complex_f),'+',aimag(field%complex_f),'i'
          endif
          !
          if (job%legacy_version) then
            !
            call molpro_duo_old_2018(field)
            !
          else
            !
            call molpro_duo(field)
            !
          endif
          !
          if (iverbose>=4) then
            write(out,'(a)') '  Spherical (real):'
            write(out,'(a,t20,i4,1x,t30,i4)') '  Lambda:',field%lambda,field%lambdaj
            if (iobject==2) write(out,'(a,t18,f8.1,t28,f8.1)') '  Sigma:',field%sigmai,field%sigmaj
          endif
        endif
        !
      enddo
      !
    enddo object_loop2
    !
    if (iverbose>=3) write(out,'("...done!"/)')
    !
    if (iverbose>=4) call TimerStop('Grid representaions')
    !
    !
    ! Lorenzo Lodi, 8 April 2015
    ! Find the minima of all potential functions (real mimima, not on the grid) and compute other
    ! equilibrium quantities
    !
    loop_pecs: do istate=1,Nestates ! loop over potential energy curves
      ! find minimum and maximum on the grid
      poten(istate)%imin  = minloc(poten(istate)%gridvalue,dim=1)
      poten(istate)%Vimin = poten(istate)%gridvalue( poten(istate)%imin )
      poten(istate)%imax  = maxloc(poten(istate)%gridvalue,dim=1)
      poten(istate)%Vimax = poten(istate)%gridvalue( poten(istate)%imax )
      poten(istate)%rimin = r(poten(istate)%imin)
      ! if minimum is at extremes of the grid and/or minimum==maximum then the potential curve has no minimum
      if( poten(istate)%imin ==1                            ) poten(istate)%zHasMinimum = .false.
      if( poten(istate)%imin ==size(poten(istate)%gridvalue)) poten(istate)%zHasMinimum = .false.
      ! if minimum is same as maximum potential is constant
      if( poten(istate)%Vimin == poten(istate)%Vimax        ) poten(istate)%zHasMinimum = .false.

      poten(istate)%V0  = poten(istate)%Vimin ! for now set the minimum to the grid-minimum
      !
      if( poten(istate)%zHasMinimum .eqv. .false. ) cycle loop_pecs ! exit if pec has no minimum

      ! For not if we have a spline interpolant we don't go on... (to be fixed)
      select case (poten(istate)%type)
        !
      case ('GRID','COUPLED-PEC-BETA','COUPLED-PEC')
        !
        ! exit if the minimum is too close to the border
        if( poten(istate)%imin-4<1 .or. poten(istate)%imin+4>grid%npoints) cycle loop_pecs 
        !
        x0  = r(poten(istate)%imin)
        fmmm = poten(istate)%gridvalue(poten(istate)%imin-3)
        fmm  = poten(istate)%gridvalue(poten(istate)%imin-2)
        fm   = poten(istate)%gridvalue(poten(istate)%imin-1)
        f0   = poten(istate)%gridvalue(poten(istate)%imin)
        fp   = poten(istate)%gridvalue(poten(istate)%imin+1)
        fpp  = poten(istate)%gridvalue(poten(istate)%imin+2)
        fppp = poten(istate)%gridvalue(poten(istate)%imin+3)

        der1 = (-fmmm + 9.0_rk*fmm-45.0_rk*fm+45._rk*fp-9.0_rk*fpp+fppp) /(60._rk*h) ! 6-point, error h^6
        der2 = (2.0_rk*(fmmm+fppp)-27._rk*(fmm+fpp)+270._rk*(fm+fp)-490._rk*f0 )/(2.0_rk*90._rk*h**2) ! 7-point, error h^6

        !  der1 = (fmm-8._rk*fm+8._rk*fp-fpp) /(6._rk*h)                          ! 4-point, error h^4
        !  der2 = (-fmm +16_rk*fm -30._rk*f0 +16._rk*fp - fpp ) / (3._rk * h**2)  ! 5-point, error h^4
        der3 = (fmmm-8._rk*fmm+13._rk*fm -13._rk*fp+8._rk*fpp-fppp) / (h**3*8.0_rk)        ! 6-point, error h^4
        der4 = (-fmmm+12._rk*fmm-39._rk*fm+56._rk*f0-39._rk*fp+12._rk*fpp-fppp )/( 6._rk* h**4)   !7-point, error h^4
        !
      case default
        !
        ! Find miminum of each PEC using Newton-type search
        ! Note: computing derivatives by finite differences is an intrinsically ill-conditioned problem
        ! because of cancellation errors. It gets worse with higher order, so
        ! we use a 6th order formula for the 1st derivative but lower order for higher
        ! derivatives. The step size `h' and the derivative formulas were chosen on the
        ! basis of tests using morse-type potentials typical for molecules.
        ! A value of the step size of about 2e-3 or larger should work best.
        !
        x0  = r(poten(istate)%imin)
        find_minimum: do i=1, max_iter_min_search

          fmmm = poten(istate)%fanalytic_field( x0-1.5_rk*h, poten(istate)%value )
          fmm  = poten(istate)%fanalytic_field( x0-h       , poten(istate)%value )
          fm   = poten(istate)%fanalytic_field( x0-h/2._rk , poten(istate)%value )
          f0   = poten(istate)%fanalytic_field( x0         , poten(istate)%value )
          fp   = poten(istate)%fanalytic_field( x0+h/2._rk , poten(istate)%value )
          fpp  = poten(istate)%fanalytic_field( x0+h       , poten(istate)%value )
          fppp = poten(istate)%fanalytic_field( x0+1.5_rk*h, poten(istate)%value )

          der1 = (-fmmm + 9._rk*fmm-45._rk*fm+45._rk*fp-9.0_rk*fpp+fppp) /(30._rk*h) ! 6-point, error h^6
          der2 = (2._rk*(fmmm+fppp)-27._rk*(fmm+fpp)+270._rk*(fm+fp)-490._rk*f0 )/(45._rk*h**2) ! 7-point, error h^6

          !  der1 = (fmm-8._rk*fm+8._rk*fp-fpp) /(6._rk*h)                          ! 4-point, error h^4
          !  der2 = (-fmm +16_rk*fm -30._rk*f0 +16._rk*fp - fpp ) / (3._rk * h**2)  ! 5-point, error h^4
          der3 = (fmmm-8._rk*fmm+13._rk*fm -13._rk*fp+8._rk*fpp-fppp) / h**3        ! 6-point, error h^4
          der4 = (-8._rk*fmmm+96._rk*fmm-312._rk*fm+448._rk*f0-312._rk*fp+ &
                  96._rk*fpp-8._rk*fppp )/( 3._rk* h**4)   !7-point, error h^4
          !  der1 = ( fp - fm ) / h                                    ! 2-point, error h^2
          !  der2 = 4._rk*( fm - 2_rk*f0 + fp ) / h**2                 ! 3-point, error h^2
          !  der3 = 4._rk*(-fmm + 2._rk*fm -2._rk*fp + fpp ) / h**3    ! 4-point, error h^2
          !  der4 = 16._rk*(fmm-4._rk*fm+6._rk*f0-4._rk*fp+fpp) / h**4 ! 5-point, error h^2

          if(der2 ==0._rk)   der2 = tiny(1._rk) ! because we are going to divide by der2
          x1 = x0 - der1/der2

          ! check convergence
          if( abs(x1 - x0) / max( abs(x0), tiny(1._rk) ) <= thresh_rel_err_min_x) exit find_minimum
          x0 = x1

        enddo find_minimum
        !
        if( i >= max_iter_min_search) poten(istate)%zHasMinimum = .false.
        !
      end select
      !
      if( der2 < 0._rk ) poten(istate)%zHasMinimum = .false.
      poten(istate)%re  = x0
      poten(istate)%V0  = f0
      poten(istate)%V1  = der1
      poten(istate)%V2  = der2
      poten(istate)%V3  = der3
      poten(istate)%V4  = der4
      ! From formulas 4.67 to 4.72 (pag. 155-156) of I. N. Levine, Molecular Spectroscopy, John Wiley & Sons (1975)
      poten(istate)%we  = bohr*sqrt(abs(der2)*hartree / (amass*umatoau) )
      poten(istate)%B0  = 0.5_rk*bohr**2*hartree /( amass*umatoau * x0**2 )
      poten(istate)%xe  = (  (poten(istate)%B0**2*x0**4) / (12._rk*poten(istate)%we**5) )  &
                          * (10._rk*poten(istate)%B0*der3**2*x0**2-3._rk*der4*poten(istate)%we**2)
      poten(istate)%alphae  = -( 2._rk*poten(istate)%B0**2 / ( poten(istate)%we ) ) &
                              * (3._rk + (2._rk*poten(istate)%B0*der3*x0**3)/poten(istate)%we**2 )
      poten(istate)%Debar  = (4._rk*poten(istate)%B0**3) / ( poten(istate)%we**2 )
      poten(istate)%Y00  = ( 9._rk*der4*poten(istate)%we**2 - 14._rk*poten(istate)%B0*der3**2*x0**2 ) &
                           *((poten(istate)%B0**2 * x0**4) / ( 144._rk*poten(istate)%we**4) )

      ! This is an approximation to the energy of the v=0, J=0 level assuming Spin=0,
      !  Lambda=0 (1 Sigma term) and neglecting all couplings (spin-orbit, non-adiabatic,...).
      poten(istate)%approxEJ0 = poten(istate)%Y00 + poten(istate)%V1 &
                                + poten(istate)%we*0.5_rk &
                                - poten(istate)%we*poten(istate)%xe*0.5_rk**2
      ! This is an approximation to the energy of the physically-possible v=0
      ! level, still desregarding couplings to other curves (spin-orbit etc).
      ! NB: TO BE FIXED! the expression below is incorrect
      poten(istate)%approxEJmin = poten(istate)%approxEJ0 - poten(istate)%alphae*0.5_rk*poten(istate)%Omega_min &
                                  - poten(istate)%Debar* ( poten(istate)%Omega_min*(poten(istate)%Omega_min+1) )**2

    enddo loop_pecs

    ipotmin    = 1 ! find state with lowest-lying pec
    job%potmin = poten(ipotmin)%V0
    do istate=1,Nestates
      if( poten(istate)%V0 <= job%potmin ) then
        ipotmin = istate
        job%potmin = poten(istate)%V0
      endif
    enddo
    job%potmin = poten(ipotmin)%V0
    !
    !
    if(iverbose >= 6 )  write(out, '(A, F30.6, A)')   'The lowest lying energy point has energy ', job%potmin, ' cm^-1'
    if( job%zShiftPECsToZero ) then ! shift all PECs relative to the lowest point in all electronic curves
      if(iverbose >= 6)  write(out, '(A, F30.6, A)') 'Shifting all potential energy curves by  ', job%potmin, ' cm^-1'
      do istate=1,Nestates
        poten(istate)%gridvalue(:) = poten(istate)%gridvalue(:)-job%potmin
      enddo
    else
      if(iverbose >= 6) write(out, '(A, F30.6, A)') 'Potential energy curves not shifted.'
    endif
    !
    call check_and_print_field(Nestates,iverbose,poten,"Potential functions:")
    !
    call check_and_print_coupling(Nspinorbits,iverbose,spinorbit,"Spin-Orbit:")
    call check_and_print_coupling(Nlxly,      iverbose,lxly,     "<L+> functions:")
    call check_and_print_coupling(NL2,        iverbose,l2,       "<L**2> functions:")
    call check_and_print_coupling(Nss,        iverbose,spinspin, "Spin-spin functions:")
    call check_and_print_coupling(Nsso,       iverbose,spinspino,"Spin-spin-o (non-diagonal) functions:")
    call check_and_print_coupling(Nsr,        iverbose,spinrot,  "Spin-rotation functions:")
    call check_and_print_coupling(Nbobrot,    iverbose,bobrot,   "Bob-Rot functions:")
    call check_and_print_coupling(Ndiabatic,  iverbose,diabatic, "Diabatic functions:")
    call check_and_print_coupling(Nlambdaopq, iverbose,lambdaopq,"Lambda-opq:")
    call check_and_print_coupling(Nlambdap2q, iverbose,lambdap2q,"Lambda-p2q:")
    call check_and_print_coupling(Nlambdaq,   iverbose,lambdaq,  "Lambda-q:")
    call check_and_print_coupling(Nlambdam,   iverbose,lambdam,  "Lambda-m:")
    call check_and_print_coupling(Nlambdan,   iverbose,lambdan,  "Lambda-n:")
    call check_and_print_coupling(Nso_eta,    iverbose,spinorbit_eta, "Spin-orbit-eta:")
    call check_and_print_coupling(Nss_theta,  iverbose,spinspin_theta,"Spin-spin-theta:")
    call check_and_print_coupling(Nnac,       iverbose,nac,  "NACouplings")
    call check_and_print_coupling(Nbobvib,    iverbose,bobvib,   "Bob-Vib correction:")
    if(associated(dipoletm)) &
      call check_and_print_coupling(Ndipoles,   iverbose,dipoletm, "Dipole moment functions:")
    if(associated(quadrupoletm)) &
      call check_and_print_coupling(nQuadrupoles,iverbose,quadrupoletm, "Quadrupole moment functions:")
    if(associated(magnetictm)) &
      call check_and_print_coupling(nMagneticDipoles,iverbose,magnetictm, "Magnetic dipole moment functions:")
    if(associated(magnetrot)) &
      call check_and_print_coupling(nMagneticRotDipoles,iverbose,magnetrot, "Magnetic rotational dipole moment functions:")
    !
  contains
    !
    subroutine molpro_duo(field)
      !
      use lapack,only : lapack_heev
      !
      type(fieldT),intent(inout) :: field
      integer(ik) :: ix_lz_y,jx_lz_y,iroot,jroot,il_temp,ngrid
      complex(rk) :: a(2,2),b(2,2),coupling(2,2),f_t(2,2),b0(2,2),c
      real(rk)    :: lambda_i(2),lambda_j(2)
      !
      ngrid = grid%npoints
      !
      ix_lz_y = field%ix_lz_y
      jx_lz_y = field%jx_lz_y
      !
      a = 0 ; b = 0
      !
      a(1,1) =  cmplx(1.0_rk,0.0_rk, kind=rk)
      b(1,1) =  cmplx(1.0_rk,0.0_rk, kind=rk)
      a(2,2) =  cmplx(1.0_rk,0.0_rk, kind=rk)
      b(2,2) =  cmplx(1.0_rk,0.0_rk, kind=rk)
      !
      iroot = 1
      jroot = 1
      !
      if (ix_lz_y/=0) then
        a = 0
        a(1,2) = cmplx(0.0_rk,ix_lz_y , kind=rk)
        a(2,1) = cmplx(0.0_rk,-ix_lz_y, kind=rk)
        !
        call lapack_heev(a,lambda_i)
        !
        ! swap to have the first root positive
        !
        f_t = a
        a(:,1) = f_t(:,2)
        a(:,2) = f_t(:,1)
        !
        il_temp = lambda_i(2)
        lambda_i(2) = lambda_i(1)
        lambda_i(1) = il_temp
        !
        field%lambda = nint(lambda_i(1))
        !
        a = a*cmplx(0.0_rk,1.0_rk, kind=rk)
        !
      elseif (poten(field%istate)%parity%pm==-1) then
        !
        a(1,1) =  cmplx(0.0_rk,1.0_rk, kind=rk)
        !
      endif
      !
      if (jx_lz_y/=0) then
        b = 0
        b(1,2) = cmplx(0.0_rk,jx_lz_y , kind=rk)
        b(2,1) = cmplx(0.0_rk,-jx_lz_y, kind=rk)
        !
        b0 = b
        !
        call lapack_heev(b,lambda_j)
        !
        ! swap to have the first root positive
        !
        f_t = b
        b(:,1) = f_t(:,2)
        b(:,2) = f_t(:,1)
        !
        il_temp = lambda_j(2)
        lambda_j(2) = lambda_j(1)
        lambda_j(1) = il_temp
        !
        field%lambdaj = nint(lambda_j(1))
        !
        b = b*cmplx(0.0_rk,1.0_rk, kind=rk)
        !
        f_t = matmul( conjg(transpose(b)),matmul(b0,(b)) )
        !
      elseif (poten(field%jstate)%parity%pm==-1) then
        !
        b(1,1) =  cmplx(0.0_rk,1.0_rk, kind=rk)
        !
      endif
      !
      ! Check the selection rules
      select case(trim(field%class))
        !
      case('SPINORBIT','ABINITIO-SPINORBIT')
        !
        if ((nint(field%sigmaj-field%sigmai))/=(field%lambda-field%lambdaj)) then
          !
          ! try to select the root#2 for the i-state first
          !
          if (field%lambda/=0.and.(nint(field%sigmaj-field%sigmai))==( lambda_i(2)-field%lambdaj ) ) then
            !
            il_temp = lambda_i(2)
            lambda_i(2) = lambda_i(1)
            lambda_i(1) = il_temp
            !
            field%lambda = nint(lambda_i(1))
            !
            f_t = a
            a(:,1) = f_t(:,2)
            a(:,2) = f_t(:,1)
            !
          elseif( field%lambdaj/=0.and.(nint(field%sigmaj-field%sigmai))==( field%lambda-lambda_j(2) ) ) then
            !
            il_temp = lambda_j(2)
            lambda_j(2) = lambda_j(1)
            lambda_j(1) = il_temp
            !
            jroot = 2
            field%lambdaj = nint(lambda_j(1))
            !
            f_t = b
            b(:,1) = f_t(:,2)
            b(:,2) = f_t(:,1)
            !
          elseif( field%lambdaj/=0.and.(nint(field%sigmaj-field%sigmai))==( lambda_i(2)-lambda_j(2) ) ) then
            !
            il_temp = lambda_i(2)
            lambda_i(2) = lambda_i(1)
            lambda_i(1) = il_temp
            !
            field%lambda = nint(lambda_i(1))
            !
            il_temp = lambda_j(2)
            lambda_j(2) = lambda_j(1)
            lambda_j(1) = il_temp
            !
            jroot = 2
            field%lambdaj = nint(lambda_j(1))
            !
            f_t = a
            a(:,1) = f_t(:,2)
            a(:,2) = f_t(:,1)
            !
            f_t = b
            b(:,1) = f_t(:,2)
            b(:,2) = f_t(:,1)
            !
          else
            !
            write(out,"(/'molpro_duo: cannot find selecion rule for',2i8,3x,a)") field%iref,field%jref,trim(field%class)
            write(out,"(' sigma = ',2f8.1,' lambda (i) = ',i4,' lamda (j) = ',i4)") field%sigmai, field%sigmaj, &
              int(lambda_i(1)),int(lambda_j(1))
            stop 'molpro_duo: cannot find the selecion rules'
          endif
          !
        endif
        !
      case ('L+','ABINITIO-LX','ABINITIO-L+','MAGNETIC')
        !
        !write(out,"('molpro_duo: this L+-part is not implemented')")
        !stop 'molpro_duo: this L+-part is not implemented'
        !
      case ('DIPOLE')
        !
        !write(out,"('molpro_duo: this Dipole-part is not implemented')")
        !stop 'molpro_duo: this Dipole-part is not implemented'
        !
      case default
        !
        write(out,"(/'molpro_duo: this part is not implemented:',a)") trim(field%class)
        stop 'molpro_duo: this part is not implemented'
        !
      end select
      !
      !omp parallel do private(i) schedule(guided)
      do i=1,ngrid
        !
        coupling = 0
        if (ix_lz_y==0.and.jx_lz_y==0) then
          !
          coupling(1,1) = field%gridvalue(i)*field%complex_f
          !
        elseif(ix_lz_y/=0.and.jx_lz_y==0) then
          !
          select case(trim(field%class))
            !
          case('SPINORBIT','ABINITIO-SPINORBIT')
            !
            if (abs(nint(field%sigmaj-field%sigmai))/=abs(field%lambda-field%lambdaj)) then
              !
              write(out,"(/'molpro_duo: SO ',2i4,'; illegal selection rules, sigma = ',2f8.1,' lambda = ',2i4)") &
                field%iref,field%jref,field%sigmai,field%sigmaj,field%lambda,field%lambdaj
              stop 'molpro_duo: illegal selection rules '
              !
            endif
            !
            ! for SOX it is either <1.2|SOX (regular) or <1.3|SOY (iregular)
            !
            if (poten(field%jstate)%parity%pm==-1) then
              !
              ! regular
              coupling(1,1) = field%gridvalue(i)*field%complex_f
              coupling(2,1) =-coupling(1,1)*conjg(a(1,2)/a(2,2))
              !
            else
              !
              ! irregular
              coupling(2,1) = field%gridvalue(i)*field%complex_f
              coupling(1,1) =-coupling(2,1)*conjg(a(2,2)/a(1,2))
              !
            endif
            !
          case ('L+','ABINITIO-LX','ABINITIO-L+','MAGNETIC')
            !
            if (poten(field%jstate)%parity%pm==-1) then
              !
              ! regular
              coupling(1,1) = field%gridvalue(i)*field%complex_f
              coupling(2,1) =-coupling(1,1)*conjg(a(1,2)/a(2,2))
              !
            else
              !
              ! iregular
              coupling(2,1) = field%gridvalue(i)*field%complex_f
              coupling(1,1) = -coupling(2,1)*conjg(a(2,2)/a(1,2))
              !
            endif
            !
          case ('DIPOLE')
            !
            if (poten(field%jstate)%parity%pm==-1) then
              !
              ! iregular
              coupling(2,1) = field%gridvalue(i)*field%complex_f*(-sqrt(0.5_rk))
              coupling(1,1) =-coupling(2,1)*conjg(a(2,2)/a(1,2))
              !
            else
              !
              ! regular
              coupling(1,1) = field%gridvalue(i)*field%complex_f*(-sqrt(0.5_rk))
              coupling(2,1) =-coupling(1,1)*conjg(a(1,2)/a(2,2))
              !
            endif
            !
          case default
            !
            write(out,"(/'molpro_duo (lambdaj=0): for class ',a,' is not implemented ')") field%class
            stop 'molpro_duo: not for this object'
            !
          end select
          !
        elseif(ix_lz_y==0.and.jx_lz_y/=0) then
          !
          select case(trim(field%class))
            !
          case('SPINORBIT','ABINITIO-SPINORBIT')
            !
            if (abs(nint(field%sigmaj-field%sigmai))/=abs(field%lambda-field%lambdaj)) then
              !
              write(out,"(/'molpro_duo: SO ',2i4,'; illegal selection rules, sigma = ',2f8.1,' lambda = ',2i4)") &
                field%iref,field%jref,field%sigmai,field%sigmaj,field%lambda,field%lambdaj
              stop 'molpro_duo: illegal selection rules '
              !
            endif
            !
            ! The following relations are found using the condition <0,Sigma|SOX+SOY|+/-1,Sigma+/-1> = 0
            ! Regualr case is for <0|SOX|Pix> and iregular is for <0|SOX|Piy>
            !
            if (poten(field%istate)%parity%pm==-1) then
              !
              ! regular
              coupling(1,1) = field%gridvalue(i)*field%complex_f
              coupling(1,2) =-coupling(1,1)*b(1,2)/b(2,2)
              !
            else
              !
              ! iregular
              coupling(1,2) = field%gridvalue(i)*field%complex_f
              coupling(1,1) =-coupling(1,2)*b(2,2)/b(1,2)
              !
            endif
            !
          case('L+','ABINITIO-LX','ABINITIO-L+','MAGNETIC')
            !
            ! The following relations are found using the condition <0|LX+iLY|+1> = 0
            ! Regualr case is for <0|LX|Pix> and iregular is for <0|LX|Piy>
            !
            if (poten(field%istate)%parity%pm==-1) then
              !
              ! regular
              coupling(1,1) = field%gridvalue(i)*field%complex_f
              coupling(1,2) =-coupling(1,1)*b(1,2)/b(2,2)
              !
            else
              !
              ! iregular
              coupling(1,2) = field%gridvalue(i)*field%complex_f
              coupling(1,1) =-coupling(1,2)*b(2,2)/b(1,2)
              !
            endif
            !
          case ('DIPOLE')
            !
            ! The following relations are found using the condition <0|-mux/sqrt(2)+imuy/sqrt(2)|+1> = 0
            ! Regualr case is for <0|muX|Pix> and iregular is for <0|mux|Piy>
            !
            if (poten(field%istate)%parity%pm==-1) then
              !
              coupling(1,2) = field%gridvalue(i)*field%complex_f*(-sqrt(0.5_rk))
              coupling(1,1) = -coupling(1,2)*b(2,2)/b(1,2)
              !
            else
              !
              coupling(1,1) = field%gridvalue(i)*field%complex_f*(-sqrt(0.5_rk))
              coupling(1,2) = -coupling(1,1)*b(1,2)/b(2,2)
              !
            endif
            !
          case default
            !
            write(out,"(/'molpro_duo (lambdai=0): for class ',a,' is not implemented ')") field%class
            stop 'molpro_duo: not for this object'
            !
          end select
          !
        elseif (abs(ix_lz_y)/=abs(jx_lz_y)) then
          !
          select case(trim(field%class))
            !
          case('SPINORBIT','ABINITIO-SPINORBIT')
            !
            if (abs(nint(field%sigmaj-field%sigmai))/=abs(field%lambda-field%lambdaj)) then
              !
              write(out,"(/'molpro_duo: SO ',2i4,'; illegal selection rules, sigma = ',2f8.1,' lambda = ',2i4)") &
                field%iref,field%jref,field%sigmai,field%sigmaj,field%lambda,field%lambdaj
              stop 'molpro_duo: illegal selection rules '
              !
            endif
            !
            c = field%gridvalue(i)*field%complex_f
            !
            !coupling(1,1) =  0
            !coupling(1,2) =  c
            !coupling(2,1) =  -c*conjg(a(1,1))*b(2,2)/(conjg(a(2,1))*b(1,2))
            !coupling(2,2) =  0
            !
            ! these cominations are found using the following three conditions
            ! <-Lamba,Sigma|SO|Lambda',Sigma'> = 0
            ! <Lamba,Sigma|SO|-Lambda',Sigma'> = 0
            ! <-Lamba,Sigma|SO|-Lambda',Sigma'> = 0
            ! where we assume
            ! c = <x|LSX|y> and  < Lamba,Sigma|SO|Lambda',Sigma'> /= 0
            !
            coupling(1,1) =  -c*b(2,2)/b(1,2)
            coupling(1,2) =   c
            coupling(2,1) =   c*conjg(a(1,2)/a(2,2))*b(2,2)/b(1,2)
            coupling(2,2) =  -c*conjg(a(1,2)/a(2,2))
            !
          case('DIPOLE')
            !
            if (abs(field%lambda-field%lambdaj)/=1) then
              !
              write(out,"('molpro_duo: DIPOLE ',2i4,'; illegal selection rules for lambda = ',2i4,' not +/-1')") &
                field%iref,field%jref,field%lambda,field%lambdaj
              stop 'molpro_duo: illegal selection rules for transition dipole'
              !
            endif
            !
            c = -field%gridvalue(i)*field%complex_f*sqrt(0.5_rk)
            !
            ! maple for Lx
            !c = -conjugate(A[1,2])*a/conjugate(A[2,2]), b = -a*B[1,2]/B[2,2],
            !d = B[1,2]*conjugate(A[1,2])*a/(B[2,2]*conjugate(A[2,2]))
            ! m+ = -1/sqrt(2)l+
            !
            ! these cominations are found using the following three conditions
            ! <-Lamba|r+|Lambda'> = 0
            ! <Lamba|r+|-Lambda'> = 0
            ! <-Lamba|r+|-Lambda'> = 0
            ! where we assume
            ! c = <x|r+|x> and < Lamba|L+|Lambda'> /= 0
            !
            coupling(1,1) =  c
            coupling(1,2) = -c*b(1,2)/b(2,2)
            coupling(2,1) = -c*conjg(a(1,2)/a(2,2))
            coupling(2,2) =  c*conjg(a(1,2)/a(2,2))*b(1,2)/b(2,2)
            !
            !coupling(1,1) =  -c*b(2,2)/b(1,2)
            !coupling(1,2) =   c
            !coupling(2,1) =   c*conjg(a(1,2)/a(2,2))*b(2,2)/b(1,2)
            !coupling(2,2) =  -c*conjg(a(1,2)/a(2,2))
            !
          case('L+','ABINITIO-LX','ABINITIO-L+','MAGNETIC')
            !
            if (abs(field%lambda-field%lambdaj)/=1) then
              !
              write(out,"('molpro_duo: L+ ',2i4,'; illegal selection rules for lambda = ',2i4,' not +/-1')") &
                field%iref,field%jref,field%lambda,field%lambdaj
              stop 'molpro_duo: L+ illegal selection rules for transition dipole'
              !
            endif
            !
            ! The <x|Lx+iLy|y> element is <x|Lz|y>
            !
            c = field%gridvalue(i)*field%complex_f
            !
            ! maple:
            !
            !d = -b*conjugate(A[1,2])/conjugate(A[2,2]), c = B[2,2]*b*conjugate(A[1,2])/(B[1,2]*conjugate(A[2,2])),
            !a = -B[2,2]*b/B[1,2]
            !
            ! these cominations are found using the following three conditions
            ! <-Lamba|L+|Lambda'> = 0
            ! <Lamba|L+|-Lambda'> = 0
            ! <-Lamba|L+|-Lambda'> = 0
            ! where we assume
            ! c = <x|L+|y> and  < Lamba|L+|Lambda'> /= 0
            !
            coupling(1,1) = -c*b(2,2)/b(1,2)
            coupling(1,2) =  c
            coupling(2,1) =  c*conjg(a(1,2)/a(2,2))*b(2,2)/b(1,2)
            coupling(2,2) = -c*conjg(a(1,2)/a(2,2))
            !
          case default
            !
            write(out,"('molpro_duo (lambdaj<>lambdai): for class ',a,' is not implemented ')") field%class
            stop 'molpro_duo: not for this object'
            !
          end select
          !
        else
          !
          select case(trim(field%class))
            !
          case('SPINORBIT','ABINITIO-SPINORBIT')
            !
            if (nint(field%sigmaj-field%sigmai)/=0) then
              !
              write(out,"('molpro_duo: SOZ ',2i4,'; illegal selection rules, sigma = ',2f8.1,' lambda = ',2i4)") &
                field%iref,field%jref,field%sigmai,field%sigmaj,field%lambda,field%lambdaj
              stop 'molpro_duo: SOZ illegal selection rules '
              !
            endif
            !
            if ( field%sigmai<0 ) then
              !
              !write(out,"('molpro_duo: SO ',2i4,'; illegal reference sigmai <0 ',2f8.1)") &
              !      field%iref,field%jref,field%sigmai,field%sigmaj
              !stop 'molpro_duo: illegal reference sigmai'
              !
            endif
            !
            c = field%gridvalue(i)*field%complex_f
            !
            !coupling(1,1) =  c
            !coupling(1,2) =  0
            !coupling(2,1) =  0
            !coupling(2,2) = -c*b(1,2)/b(2,2)*conjg(a(1,1))/conjg(a(2,1))
            !
            coupling(1,1) =  0
            coupling(1,2) =  c
            coupling(2,1) = -conjg(a(1,1))*c*b(2,2)/(conjg(a(2,1))*b(1,2))
            coupling(2,2) =  0
            !
          case('DIPOLE')
            !
            if (abs(field%lambda-field%lambdaj)/=0) then
              !
              write(out,"('molpro_duo: DMZ ',2i4,'; illegal selection rules for lambda = ',2i4,' not 0')") &
                field%iref,field%jref,field%lambda,field%lambdaj
              stop 'molpro_duo: illegal selection rules for DMZ'
              !
            endif
            !
            c = field%gridvalue(i)*field%complex_f
            !
            !coupling(1,1) =  0
            !coupling(1,2) =  c
            !coupling(2,1) = -conjg(a(1,1))*c*b(2,2)/(conjg(a(2,1))*b(1,2))
            !coupling(2,2) =  0
            !
            coupling(1,1) =  c
            coupling(1,2) =  0
            coupling(2,1) =  0
            coupling(2,2) =  c
            !
          case default
            !
            write(out,"('molpro_duo: for class ',a,' is not implemented ')") field%class
            stop 'molpro_duo: not for this object'
            !
          end select
          !
        endif
        !
        f_t = matmul( conjg(transpose(a)),matmul(coupling,(b)) )
        !
        field%gridvalue(i) = real(f_t(1,1))
        !
        if (any( abs( aimag( f_t ) )>small_ ) ) then
          !
          write(out,"(/'molpro_duo: ',a,' ',2i3,'; duo-complex values ',8f8.1)") trim(field%class),field%iref,&
            field%jref,f_t(:,:)

          write(out,"('Please check the MOLPRO output and use FACTOR I if required')")
          write(out,"('It is important that MOLPROS LSX (spin-orbit-x), LX and DMX (dipole-x) values are used')")
          write(out,"('If this is input from older publications (before 2019) please try keyword LEGACY anywhere in input')")
          write(out,"('This will use the previously standard for the molpro objects')")
          stop 'molpro_duo error: duo-complex values'
          !
        endif
        !
        if (abs( real( f_t(1,1) ) )<=sqrt(small_) .and.abs(field%gridvalue(i))>sqrt(small_)) then
          !
          write(out,"('molpro_duo: ',a,' ',2i3,'; duo-zero values ',8f8.1)") trim(field%class),field%iref,field%jref,f_t(:,:)
          stop 'molpro_duo: duo-zero values ?'
          !
        endif
        !
      enddo
      !omp end parallel do

    end subroutine molpro_duo

    subroutine molpro_duo_old_2018(field)
      !
      use lapack,only : lapack_heev
      !
      type(fieldT),intent(inout) :: field
      integer(ik) :: ix_lz_y,jx_lz_y,iroot,jroot,il_temp,ngrid
      complex(rk) :: a(2,2),b(2,2),coupling(2,2),f_t(2,2),b0(2,2),c
      real(rk)    :: lambda_i(2),lambda_j(2)
      !
      ngrid = grid%npoints
      !
      ix_lz_y = field%ix_lz_y
      jx_lz_y = field%jx_lz_y
      !
      a = 0 ; b = 0
      !
      a(1,1) =  cmplx(1.0_rk,0.0_rk, kind=rk)
      b(1,1) =  cmplx(1.0_rk,0.0_rk, kind=rk)
      a(2,2) =  cmplx(1.0_rk,0.0_rk, kind=rk)
      b(2,2) =  cmplx(1.0_rk,0.0_rk, kind=rk)
      !
      iroot = 1
      jroot = 1
      !
      if (ix_lz_y/=0) then
        a = 0
        a(1,2) = cmplx(0.0_rk,ix_lz_y , kind=rk)
        a(2,1) = cmplx(0.0_rk,-ix_lz_y, kind=rk)
        !
        call lapack_heev(a,lambda_i)
        !
        ! swap to have the first root positive
        !
        f_t = a
        a(:,1) = f_t(:,2)
        a(:,2) = f_t(:,1)
        !
        il_temp = lambda_i(2)
        lambda_i(2) = lambda_i(1)
        lambda_i(1) = il_temp
        !
        field%lambda = nint(lambda_i(1))
        !
        a = a*cmplx(0.0_rk,1.0_rk, kind=rk)
        !
      elseif (poten(field%istate)%parity%pm==-1) then
        !
        a(1,1) =  cmplx(0.0_rk,1.0_rk, kind=rk)
        !
      endif
      !
      if (jx_lz_y/=0) then
        b = 0
        b(1,2) = cmplx(0.0_rk,jx_lz_y , kind=rk)
        b(2,1) = cmplx(0.0_rk,-jx_lz_y, kind=rk)
        !
        b0 = b
        !
        call lapack_heev(b,lambda_j)
        !
        ! swap to have the first root positive
        !
        f_t = b
        b(:,1) = f_t(:,2)
        b(:,2) = f_t(:,1)
        !
        il_temp = lambda_j(2)
        lambda_j(2) = lambda_j(1)
        lambda_j(1) = il_temp
        !
        field%lambdaj = nint(lambda_j(1))
        !
        b = b*cmplx(0.0_rk,1.0_rk, kind=rk)
        !
        f_t = matmul( conjg(transpose(b)),matmul(b0,(b)) )
        !
      elseif (poten(field%jstate)%parity%pm==-1) then
        !
        b(1,1) =  cmplx(0.0_rk,1.0_rk, kind=rk)
        !
      endif
      !
      ! Check the selection rules
      select case(trim(field%class))
        !
      case('SPINORBIT','ABINITIO-SPINORBIT')
        !
        if ((nint(field%sigmaj-field%sigmai))/=(field%lambda-field%lambdaj)) then
          !
          ! try to select the root#2 for the i-state first
          !
          if (field%lambda/=0.and.(nint(field%sigmaj-field%sigmai))==( lambda_i(2)-field%lambdaj ) ) then
            !
            il_temp = lambda_i(2)
            lambda_i(2) = lambda_i(1)
            lambda_i(1) = il_temp
            !
            field%lambda = nint(lambda_i(1))
            !
            f_t = a
            a(:,1) = f_t(:,2)
            a(:,2) = f_t(:,1)
            !
          elseif( field%lambdaj/=0.and.(nint(field%sigmaj-field%sigmai))==( field%lambda-lambda_j(2) ) ) then
            !
            il_temp = lambda_j(2)
            lambda_j(2) = lambda_j(1)
            lambda_j(1) = il_temp
            !
            jroot = 2
            field%lambdaj = nint(lambda_j(1))
            !
            f_t = b
            b(:,1) = f_t(:,2)
            b(:,2) = f_t(:,1)
            !
          elseif( field%lambdaj/=0.and.(nint(field%sigmaj-field%sigmai))==( lambda_i(2)-lambda_j(2) ) ) then
            !
            il_temp = lambda_i(2)
            lambda_i(2) = lambda_i(1)
            lambda_i(1) = il_temp
            !
            field%lambda = nint(lambda_i(1))
            !
            il_temp = lambda_j(2)
            lambda_j(2) = lambda_j(1)
            lambda_j(1) = il_temp
            !
            jroot = 2
            field%lambdaj = nint(lambda_j(1))
            !
            f_t = a
            a(:,1) = f_t(:,2)
            a(:,2) = f_t(:,1)
            !
            f_t = b
            b(:,1) = f_t(:,2)
            b(:,2) = f_t(:,1)
            !
          else
            !
            write(out,"(/'molpro_duo: cannot find selecion rule for',2i8,3x,a)") field%iref,field%jref,trim(field%class)
            write(out,"(' sigma = ',2f8.1,' lambda (i) = ',i4,' lamda (j) = ',i4)") field%sigmai, field%sigmaj, &
              int(lambda_i(1)),int(lambda_j(1))
            stop 'molpro_duo: cannot find the selecion rules'
          endif
          !
        endif
        !
      case ('L+','ABINITIO-LX','ABINITIO-L+','MAGNETIC')
        !
        !write(out,"('molpro_duo: this L+-part is not implemented')")
        !stop 'molpro_duo: this L+-part is not implemented'
        !
      case ('DIPOLE')
        !
        !write(out,"('molpro_duo: this Dipole-part is not implemented')")
        !stop 'molpro_duo: this Dipole-part is not implemented'
        !
      case default
        !
        write(out,"(/'molpro_duo: this part is not implemented:',a)") trim(field%class)
        stop 'molpro_duo: this part is not implemented'
        !
      end select
      !
      !omp parallel do private(i) schedule(guided)
      do i=1,ngrid
        !
        coupling = 0
        if (ix_lz_y==0.and.jx_lz_y==0) then
          !
          coupling(1,1) = field%gridvalue(i)*field%complex_f
          !
        elseif(ix_lz_y/=0.and.jx_lz_y==0) then
          !
          !if ( lambda_i(1)/=1_rk.or.lambda_i(2)/=-1.0_rk) then
          !  !
          !  write(out,"('molpro_duo: lambda_i ',2f8.1,' are not -1 and 1, coupling')") lambda_i,field%iref,field%jref
          !  !stop 'molpro_duo: not for this object'
          !  !
          !endif
          !
          select case(trim(field%class))
            !
          case('SPINORBIT','ABINITIO-SPINORBIT')
            !
            if (abs(nint(field%sigmaj-field%sigmai))/=abs(field%lambda-field%lambdaj)) then
              !
              write(out,"(/'molpro_duo: SO ',2i4,'; illegal selection rules, sigma = ',2f8.1,' lambda = ',2i4)") &
                field%iref,field%jref,field%sigmai,field%sigmaj,field%lambda,field%lambdaj
              stop 'molpro_duo: illegal selection rules '
              !
            endif
            !
            if ( field%sigmai<0 ) then
              !
              !write(out,"('molpro_duo: SO ',2i4,'; illegal reference sigmai <0 ?',2f8.1)") &
              !    field%iref,field%jref,field%sigmai,field%sigmaj
              !stop 'molpro_duo: illegal reference sigmai'
              !
            endif
            !
            ! for SOX it is always <1.3| which is given, i.e. we need to solve for the 1st, <1.2| component:
            !
            if (field%lambda>0) then
              !
              coupling(2,1) = field%gridvalue(i)*field%complex_f
              coupling(1,1) =-field%gridvalue(i)*field%complex_f*conjg(a(2,2))/conjg(a(1,2))
              !
            else
              !
              coupling(2,1) = field%gridvalue(i)*field%complex_f
              coupling(1,1) =-field%gridvalue(i)*field%complex_f*conjg(a(2,1))/conjg(a(1,1))
              !
            endif
            !
          case ('L+','ABINITIO-LX','ABINITIO-L+','MAGNETIC')
            !
            ! eigen-vector 2 is for Lambda
            !
            coupling(1,1) = field%gridvalue(i)*field%complex_f*cmplx(0.0_rk,-1.0_rk,kind=rk)
            coupling(2,1) = field%gridvalue(i)*field%complex_f*cmplx(0.0_rk, 1.0_rk,kind=rk)*conjg(a(1,2))/conjg(a(2,2))
            !
          case ('DIPOLE')
            !
            ! eigen-vector 1 is for -Lambda
            !
            coupling(1,1) = field%gridvalue(i)*field%complex_f*(-sqrt(0.5_rk))
            coupling(2,1) = field%gridvalue(i)*field%complex_f*(conjg(a(1,2)/a(2,2))*sqrt(0.5_rk))
            !
          case default
            !
            write(out,"(/'molpro_duo (lambdaj=0): for class ',a,' is not implemented ')") field%class
            stop 'molpro_duo: not for this object'
            !
          end select
          !
        elseif(ix_lz_y==0.and.jx_lz_y/=0) then
          !
          !if (lambda_j(1)/=1_rk.or.lambda_j(2)/=-1.0_rk) then
          !  !
          !  !write(out,"('molpro_duo: lambda_j ',2f8.1,' are not -1 and 1, coupling for states',2i)") lambda_j,
          !                                                                                field%iref,field%jref
          !  !stop 'molpro_duo: not for this object'
          !  !
          !endif
          !
          select case(trim(field%class))
            !
          case('SPINORBIT','ABINITIO-SPINORBIT')
            !
            if (abs(nint(field%sigmaj-field%sigmai))/=abs(field%lambda-field%lambdaj)) then
              !
              write(out,"(/'molpro_duo: SO ',2i4,'; illegal selection rules, sigma = ',2f8.1,' lambda = ',2i4)") &
                field%iref,field%jref,field%sigmai,field%sigmaj,field%lambda,field%lambdaj
              stop 'molpro_duo: illegal selection rules '
              !
            endif
            !
            !if ( field%sigmaj<0 ) then
            !  !
            !  write(out,"('molpro_duo: SO ',2i4,'; illegal reference sigmaj <0 ',2f8.1)") &
            !        field%iref,field%jref,field%sigmai,field%sigmaj
            !  stop 'molpro_duo: illegal reference sigmaj'
            !  !
            !endif
            !
            ! eigen-vector 1 is for Lambda
            !
            ! for SOX the non-zero is for |y> vector, i.e. the second component of coupling
            !
            !coupling(1,1) = -field%gridvalue(i)*field%complex_f*b(1,2)/b(2,2)
            !coupling(1,2) = field%gridvalue(i)*field%complex_f

            ! for SOX it is always <1.3| which is given, i.e. we need to solve for the 1st, <1.2| component:
            !
            if (field%lambdaj>0) then
              !
              coupling(1,2) = field%gridvalue(i)*field%complex_f
              coupling(1,1) =-field%gridvalue(i)*field%complex_f*b(2,1)/b(1,1)
              !
            else
              !
              coupling(1,2) = field%gridvalue(i)*field%complex_f
              coupling(1,1) =-field%gridvalue(i)*field%complex_f*b(2,2)/b(1,2)
              !
            endif
            !
          case('L+','ABINITIO-LX','ABINITIO-L+','MAGNETIC')
            !
            ! eigen-vector 1 is for Lambda
            !
            coupling(1,1) = field%gridvalue(i)*field%complex_f*cmplx(0.0_rk, 1.0_rk,kind=rk)
            coupling(1,2) = field%gridvalue(i)*field%complex_f*cmplx(0.0_rk,-1.0_rk,kind=rk)*b(1,2)/b(2,2)
            !
          case ('DIPOLE')
            !
            ! eigen-vector 1 is for Lambda
            !
            coupling(1,1) = field%gridvalue(i)*field%complex_f*(-sqrt(0.5_rk))
            coupling(1,2) = field%gridvalue(i)*field%complex_f*(b(1,2)/b(2,2)*sqrt(0.5_rk))
            !
          case default
            !
            write(out,"(/'molpro_duo (lambdai=0): for class ',a,' is not implemented ')") field%class
            stop 'molpro_duo: not for this object'
            !
          end select
          !
        elseif (abs(ix_lz_y)/=abs(jx_lz_y)) then
          !
          select case(trim(field%class))
            !
          case('SPINORBIT','ABINITIO-SPINORBIT')
            !
            if (abs(nint(field%sigmaj-field%sigmai))/=abs(field%lambda-field%lambdaj)) then
              !
              write(out,"(/'molpro_duo: SO ',2i4,'; illegal selection rules, sigma = ',2f8.1,' lambda = ',2i4)") &
                field%iref,field%jref,field%sigmai,field%sigmaj,field%lambda,field%lambdaj
              stop 'molpro_duo: illegal selection rules '
              !
            endif
            !
            if ( field%sigmai<0 ) then
              !
              !write(out,"('molpro_duo: SO ',2i4,'; illegal reference sigmai <0 ?',2f8.1)") &
              !      field%iref,field%jref,field%sigmai,field%sigmaj
              !stop 'molpro_duo: illegal reference sigmai'
              !
            endif
            !
            c = field%gridvalue(i)*field%complex_f
            !
            coupling(1,1) =  0
            coupling(1,2) =  c
            coupling(2,1) =  -c*conjg(a(1,1))*b(2,2)/(conjg(a(2,1))*b(1,2))
            coupling(2,2) =  0
            !
          case('DIPOLE')
            !
            if (abs(field%lambda-field%lambdaj)/=1) then
              !
              write(out,"('molpro_duo: DIPOLE ',2i4,'; illegal selection rules for lambda = ',2i4,' not +/-1')") &
                field%iref,field%jref,field%lambda,field%lambdaj
              stop 'molpro_duo: illegal selection rules for transition dipole'
              !
            endif
            !
            c = -field%gridvalue(i)*field%complex_f*sqrt(0.5_rk)
            !
            ! maple for Lx
            !c = -conjugate(A[1,2])*a/conjugate(A[2,2]), b = -a*B[1,2]/B[2,2],
            !d = B[1,2]*conjugate(A[1,2])*a/(B[2,2]*conjugate(A[2,2]))
            ! m+ = -1/sqrt(2)l+
            !
            coupling(1,1) =  c
            coupling(1,2) = -c*b(1,2)/b(2,2)
            coupling(2,1) = -c*conjg(a(1,2))/conjg(a(2,2))
            coupling(2,2) =  c*b(1,2)*conjg(a(1,2))/(conjg(a(2,2))*b(2,2))
            !
          case('L+','ABINITIO-LX','ABINITIO-L+','MAGNETIC')
            !
            if (abs(field%lambda-field%lambdaj)/=1) then
              !
              write(out,"('molpro_duo: L+ ',2i4,'; illegal selection rules for lambda = ',2i4,' not +/-1')") &
                field%iref,field%jref,field%lambda,field%lambdaj
              stop 'molpro_duo: L+ illegal selection rules for transition dipole'
              !
            endif
            !
            ! The <x|Lx+iLy|y> element is <x|Lz|y>
            !
            c = field%gridvalue(i)*field%complex_f
            !
            ! maple:
            !
            !d = -b*conjugate(A[1,2])/conjugate(A[2,2]), c = B[2,2]*b*conjugate(A[1,2])/(B[1,2]*conjugate(A[2,2])),
            !a = -B[2,2]*b/B[1,2]
            !
            coupling(1,2) =  c
            coupling(1,1) = -c*b(2,2)/b(1,2)
            coupling(2,1) =  c*b(2,2)*conjg(a(1,2))/(conjg(a(2,2))*b(1,2))
            coupling(2,2) = -c*conjg(a(1,2))/conjg(a(2,2))
            !
          case default
            !
            write(out,"('molpro_duo (lambdaj<>lambdai): for class ',a,' is not implemented ')") field%class
            stop 'molpro_duo: not for this object'
            !
          end select
          !
        else
          !
          select case(trim(field%class))
            !
          case('SPINORBIT','ABINITIO-SPINORBIT')
            !
            if (nint(field%sigmaj-field%sigmai)/=0) then
              !
              write(out,"('molpro_duo: SOZ ',2i4,'; illegal selection rules, sigma = ',2f8.1,' lambda = ',2i4)") &
                field%iref,field%jref,field%sigmai,field%sigmaj,field%lambda,field%lambdaj
              stop 'molpro_duo: SOZ illegal selection rules '
              !
            endif
            !
            if ( field%sigmai<0 ) then
              !
              !write(out,"('molpro_duo: SO ',2i4,'; illegal reference sigmai <0 ',2f8.1)") &
              !      field%iref,field%jref,field%sigmai,field%sigmaj
              !stop 'molpro_duo: illegal reference sigmai'
              !
            endif
            !
            c = field%gridvalue(i)*field%complex_f
            !
            !coupling(1,1) =  c
            !coupling(1,2) =  0
            !coupling(2,1) =  0
            !coupling(2,2) = -c*b(1,2)/b(2,2)*conjg(a(1,1))/conjg(a(2,1))
            !
            coupling(1,1) =  0
            coupling(1,2) =  c
            coupling(2,1) = -conjg(a(1,1))*c*b(2,2)/(conjg(a(2,1))*b(1,2))
            coupling(2,2) =  0
            !
          case('DIPOLE')
            !
            if (abs(field%lambda-field%lambdaj)/=0) then
              !
              write(out,"('molpro_duo: DMZ ',2i4,'; illegal selection rules for lambda = ',2i4,' not 0')") &
                field%iref,field%jref,field%lambda,field%lambdaj
              stop 'molpro_duo: illegal selection rules for DMZ'
              !
            endif
            !
            c = field%gridvalue(i)*field%complex_f
            !
            !coupling(1,1) =  0
            !coupling(1,2) =  c
            !coupling(2,1) = -conjg(a(1,1))*c*b(2,2)/(conjg(a(2,1))*b(1,2))
            !coupling(2,2) =  0
            !
            coupling(1,1) =  c
            coupling(1,2) =  0
            coupling(2,1) =  0
            coupling(2,2) =  c
            !
          case default
            !
            write(out,"('molpro_duo: for class ',a,' is not implemented ')") field%class
            stop 'molpro_duo: not for this object'
            !
          end select
          !
        endif
        !
        f_t = matmul( conjg(transpose(a)),matmul(coupling,(b)) )
        !
        field%gridvalue(i) = real(f_t(1,1))
        !
        if (any( abs( aimag( f_t ) )>small_ ) ) then
          !
          write(out,"(/'molpro_duo: ',a,' ',2i3,'; duo-complex values ',8f8.1)") trim(field%class),field%iref,&
            field%jref,f_t(:,:)
          stop 'molpro_duo: duo-complex values ?'
          !
        endif
        !
        if (abs( real( f_t(1,1) ) )<=sqrt(small_) .and.abs(field%gridvalue(i))>sqrt(small_)) then
          !
          write(out,"('molpro_duo: ',a,' ',2i3,'; duo-zero values ',8f8.1)") trim(field%class),field%iref,field%jref,f_t(:,:)
          stop 'molpro_duo: duo-zero values ?'
          !
        endif
        !
      enddo
      !omp end parallel do
      !

    end subroutine molpro_duo_old_2018

    !
    subroutine check_and_print_coupling(N,iverbose,fl,name)
      !
      type(fieldT),intent(in) :: fl(:)
      integer(ik),intent(in)  :: N,iverbose
      character(len=*),intent(in) :: name
      integer(ik)             :: i,istate,ngrid
      character(len=200) :: filename
      integer :: u1
      !
      if (N<=0.or.iverbose<5) return
      !
      write(out,'(/a)') trim(name)
      !
      ngrid = grid%npoints
      !
      ! double check
      !
      do i=1,N
        !
        istate = fl(i)%istate
        jstate = fl(i)%jstate
        !
        if (trim(fl(i)%class)=='SPINORBIT'.and.(abs(fl(i)%sigmai)>fl(i)%spini.or.abs(fl(i)%sigmaj)>fl(i)%spinj)) then
          write(out,'("For N =",i4," one of sigmas (",2f8.1,") large than  spins or undefined (",2f8.1,")")') &
            i,fl(i)%sigmai,fl(i)%sigmaj,fl(i)%spini,fl(i)%spinj
          stop 'illegal sigma or spin'
        endif
        if (nint(2.0_rk*fl(i)%spini)+1/=poten(istate)%multi.or. &
            nint(2.0_rk*fl(i)%spinj)+1/=poten(jstate)%multi ) then
          write(out,'("For N =",i3," multi (",2i3,") dont agree with either of multi (",2i3,") of states ",i2," and ",i2)') &
            i,nint(2.0*fl(i)%spini)+1,nint(2.0*fl(i)%spinj)+1,poten(istate)%multi, &
            poten(jstate)%multi,istate,jstate
          stop 'illegal multi in map_fields_onto_grid'
        endif
        !
        if (  fl(i)%lambda<bad_value+1.or.fl(i)%lambdaj<bad_value+1 ) then
          write(out,'("For N =",i3," lambdas  are undefined of states ",i2," and ",i2," ",a)') &
            i,istate,jstate,trim(name)
          stop 'lambdas are undefined: map_fields_onto_grid'
        endif
        !
        if (  abs(fl(i)%lambda)/=poten(istate)%lambda.or.abs(fl(i)%lambdaj)/=poten(jstate)%lambda ) then
          write(out,'("For N =",i3," lambdas (",2i3,") dont agree with either of lambdas (",2i3,") ' // &
                'of states ",i2," and ",i2)') &
            i,fl(i)%lambda,fl(i)%lambdaj,poten(istate)%lambda, &
            poten(jstate)%lambda,istate,jstate
          stop 'illegal lambdas in map_fields_onto_grid'
        endif
        !
        if (  trim(name)=="Spin-Orbit:".and.(abs(fl(i)%sigmai)>fl(i)%spini.or.abs(fl(i)%sigmaj)>fl(i)%spinj) ) then
          write(out,'("For N =",i3," sigmas (",2f9.2,") dont agree with their spins (",2f9.2,") of states ",i2," and ",i2)') &
            i,fl(i)%sigmai,fl(i)%sigmai,fl(i)%spini, &
            fl(i)%spinj,istate,jstate
          stop 'illegal sigmas in map_fields_onto_grid'
        endif
        !
        if ( trim(name)=="Spin-Orbit:".and.(fl(i)%sigmai<bad_value+1.0.or.fl(i)%sigmaj<bad_value+1) ) then
          write(out,'("For N =",i3," sigmas are undefined for states ",i2," and ",i2," ",a)') &
            i,istate,jstate,trim(name)
          stop 'sigmas are undefined: map_fields_onto_grid'
        endif
        !
        if ( trim(name)=="Spin-Orbit:".and.(fl(i)%sigmai<bad_value+1.0.or.fl(i)%sigmaj<bad_value+1.0) ) then
          write(out,'("For N =",i3," sigmas are undefined for states ",i2," and ",i2," ",a)') &
            i,istate,jstate,trim(name)
          stop 'sigmas are undefined: map_fields_onto_grid'
        endif
        !
        if ( trim(name)=="<L+> functions:".and.istate==jstate ) then
          write(out,'("For N =",i3," Lx/L+ are defined for the same state ",i2," and ",i2," ",a)') &
            i,istate,jstate,trim(name)
          stop 'illegal  - diagonal  - L+/Lx coupling: map_fields_onto_grid'
        endif
        !
        if ( trim(name(1:6))=="Lambda".and.istate/=jstate ) then
          write(out,'("For N =",i3," Lambda-doubling must be defined for the same state, not ",i2," and ",i2," ",a)') &
            i,istate,jstate,trim(name)
          stop 'illegal  - non-diagonal  - Lambda doubling coupling: map_fields_onto_grid'
        endif
        !
        if ( trim(name)=="NACouplings".and.istate==jstate ) then
          write(out,'("For N =",i3," NACouplings must be defined for the different states, not ",i2," and ",i2," ",a)') &
            i,istate,jstate,trim(name)
          stop 'illegal  - diagonal  - NAcoupling: map_fields_onto_grid'
        endif
        !
      enddo
      !
      do istate=1,N
        write(out,'(i4,2x,a)') istate,trim(fl(istate)%name)
      enddo
      !
      !
      ! write to file if required
      if(job%print_pecs_and_couplings_to_file .eqv. .true.) then
        ! set up filename
        write(filename, '(a)') trim(name)
        i=len_trim(filename)
        if( filename(i:i) == ':') filename(i:i)=' ' !remove trailing colons
        do i=1, len_trim(filename) ! remove/change some character in the file name
          if( filename(i:i) == ' ') filename(i:i)='_' !spaces to underscores
          if( filename(i:i) == '*') filename(i:i)='_' !stars to underscores
          if( filename(i:i) == '<') filename(i:i)='_' !< to underscores
          if( filename(i:i) == '>') filename(i:i)='_' !> to underscores
          if( filename(i:i) == '(') filename(i:i)='_' !( to underscores
          if( filename(i:i) == ')') filename(i:i)='_' !) to underscores
          if( filename(i:i) == '+') filename(i:i)='p' !+ to `p'
        enddo
        filename=trim(filename) // '.dat'

        call IOstart("check and_print coupling",u1)
        open(unit=u1, file=trim(filename), status='unknown',action='write')
        write(my_fmt,'(A,I0,A)') '(f18.10,', N, '(f18.9))'
        do i=1,ngrid
          write(u1 ,my_fmt) r(i),(fl(istate)%gridvalue(i),istate=1,N)
        enddo
        close(u1)
        call IOstop("check and_print coupling")
      endif
      !
      write(my_fmt,'(A,I0,A)') '("        r(Ang)  ",2x,', N, '(i9,10x))'
      write(out,my_fmt) (istate,istate=1,N)
      !
      write(my_fmt,'(A,I0,A)') '(f18.8,', N, '(1x,f18.8))'
      do i=1,ngrid
        write(out,my_fmt) r(i),(fl(istate)%gridvalue(i),istate=1,N)
      enddo
      !
    end subroutine check_and_print_coupling
    !

    !
    subroutine check_and_print_field(N,iverbose,fl,name)
      !
      type(fieldT),intent(in) :: fl(:)
      integer(ik),intent(in)  :: N,iverbose
      character(len=*),intent(in) :: name
      integer(ik)             :: i,istate,ngrid
      character(len=100)   :: filename ! file containing tabulated field (for plotting etc)
      integer, parameter  :: u1=1001
      !
      if (N<=0.or.iverbose<5) return
      !
      write(out,'(/a)') trim(name)
      !
      ngrid = grid%npoints
      !
      do istate=1,N
        !
        write(out,'(i6,2x,a30,2x,a7,a20)') istate,trim(fl(istate)%name), "type = " , trim(fl(istate)%type)
        !
        ! double check
        if (fl(istate)%lambda == 0 .and.fl(istate)%parity%pm==0 ) then
          write(out,'("Please define the +/- symmetry of the Lambda=0 state (",i4,")")') istate
          write(out,'("It is important for the SO component")')
          stop 'Parity (+/-) for Lambda=0 undefined'
        endif
        !
      enddo
      !
      ! write to file if required
      if(job%print_pecs_and_couplings_to_file .eqv. .true.) then
        ! set up filename for output
        write(filename, '(a)') trim(name)
        i=len_trim(filename)
        if( filename(i:i) == ':') filename(i:i)=' ' !remove trailing colons
        do i=1, len_trim(filename) ! remove/change some character in the file name
          if( filename(i:i) == ' ') filename(i:i)='_' !spaces to underscores
          if( filename(i:i) == '*') filename(i:i)='_' !stars to underscores
          if( filename(i:i) == '<') filename(i:i)='_' !< to underscores
          if( filename(i:i) == '>') filename(i:i)='_' !> to underscores
          if( filename(i:i) == '(') filename(i:i)='_' !( to underscores
          if( filename(i:i) == ')') filename(i:i)='_' !) to underscores
          if( filename(i:i) == '+') filename(i:i)='p' !+ to `p'
        enddo
        filename=trim(filename) // '.dat'
        open(unit=u1, file=trim(filename), status='unknown',action='write')
        write(my_fmt, '(A,I0,A)') '(f18.10,', N, '(es22.14))'
        do i=1,ngrid
          write(u1, my_fmt) r(i),(fl(istate)%gridvalue(i),istate=1,N)
        enddo
        close(u1)
      endif
      !
      write(my_fmt, '(A,I0,A)') '("            r(Ang)",', N, '(i22))'
      write(out,my_fmt) (istate,istate=1,N)
      !
      write(my_fmt, '(A,I0,A)') '(f18.8,', N, '(es22.8))'
      do i=1,ngrid
        write(out,my_fmt) r(i),(fl(istate)%gridvalue(i),istate=1,N)
      enddo
      !
      ! write equilibrium properties
      write(out,*)
      write(out,'(A)') 'Equilibrium properties'
      !
      write(out, '(A18)',advance='no') 'imin = '
      do istate=1,N; write(out,'(I22)',advance='no') fl(istate)%imin ; enddo ! grid index for which poten is minimum
      write(out,*)
      !
      write(out, '(A18)',advance='no') 'r_imin / ang = '
      do istate=1,N; write(out,'(F22.10)',advance='no') fl(istate)%rimin ; enddo ! minimum of potential on the grid
      write(out,*)
      !
      write(out, '(A18)',advance='no') 'V(r_imin) / cm-1 = '
      do istate=1,N; write(out,'(F22.8)',advance='no') fl(istate)%Vimin ; enddo ! minimum of potential on the grid
      write(out,*)
      !
      write(out, '(A18)',advance='no') 'Has a single min?'
      do istate=1,N; 
        if(fl(istate)%zHasMinimum) then
          write(out,'(A22)',advance='no') 'Yes'
        else
          write(out,'(A22)',advance='no') ' No'
        endif
      enddo ! minimum of potential on the grid
      write(out,*)
      !
      write(out, '(A18)',advance='no') 'True r_e  / ang ='
      do istate=1,N; 
        if(fl(istate)%zHasMinimum) then
          write(out,'(F22.10)',advance='no') fl(istate)%re
        else
          write(out, '(a22)', advance='no') 'N.A.'
        endif
      enddo
      write(out,*)
      !
      write(out,'(/,A)') 'Derivatives at true re'
      !
      write(out, '(A18)',advance='no') 'der0, cm-1       ='
      do istate=1,N
        if(fl(istate)%zHasMinimum) then
          write(out,'(F22.10)',advance='no') fl(istate)%V0
        else
          write(out, '(a22)', advance='no') 'N.A.'
        endif
      enddo
      write(out,*)
      !
      write(out, '(A18)',advance='no') "der1, cm-1/ang   ="
      do istate=1,N
        if(fl(istate)%zHasMinimum) then
          write(out,'(F22.10)',advance='no') fl(istate)%V1
        else
          write(out, '(a22)', advance='no') 'N.A.'
        endif
      enddo
      write(out,*)
      !
      write(out, '(A18)',advance='no') "der2, cm-1/ang^2 ="
      do istate=1,N
        if(fl(istate)%zHasMinimum) then
          write(out,'(F22.10)',advance='no') fl(istate)%V2
        else
          write(out, '(a22)', advance='no') 'N.A.'
        endif
      enddo
      write(out,*)
      !
      write(out, '(A18)',advance='no') "der3, cm-1/ang^3 ="
      do istate=1,N
        if(fl(istate)%zHasMinimum) then
          write(out,'(F22.10)',advance='no') fl(istate)%V3
        else
          write(out, '(a22)', advance='no') 'N.A.'
        endif
      enddo
      write(out,*)
      !
      write(out, '(A18)',advance='no') "der4, cm-1/ang^4 ="
      do istate=1,N
        !
        if (abs(fl(istate)%V4)<1e14) then
          if(fl(istate)%zHasMinimum) then
            write(out,'(F22.8)',advance='no') fl(istate)%V4
          else
            write(out, '(a22)', advance='no') 'N.A.'
          endif
        endif
      enddo
      write(out,*)
      !
      write(out,*)
      !
      write(out, '(A18)',advance='no') "Harmonic we, cm-1="
      do istate=1,N
        if(fl(istate)%zHasMinimum) then
          write(out,'(F22.10)',advance='no') fl(istate)%we
        else
          write(out, '(a22)', advance='no') 'N.A.'
        endif
      enddo
      write(out,*)
      !
      write(out, '(A18)',advance='no') "Rotat. B0, cm-1="
      do istate=1,N
        if(fl(istate)%zHasMinimum) then
          write(out,'(F22.10)',advance='no') fl(istate)%B0
        else
          write(out, '(a22)', advance='no') 'N.A.'
        endif
      enddo
      write(out,*)
      !
      write(out, '(A18)',advance='no') "Anharm. const. xe="
      do istate=1,N
        if(fl(istate)%zHasMinimum) then
          write(out,'(F22.10)',advance='no') fl(istate)%xe
        else
          write(out, '(a22)', advance='no') 'N.A.'
        endif
      enddo
      write(out,*)
      !
      write(out, '(A18)',advance='no') "Coriol. ae, cm-1="
      do istate=1,N
        if(fl(istate)%zHasMinimum) then
          write(out,'(F22.10)',advance='no') fl(istate)%alphae
        else
          write(out, '(a22)', advance='no') 'N.A.'
        endif
      enddo
      write(out,*)
      !
      write(out, '(A18)',advance='no') "Centr. De, cm-1="
      do istate=1,N
        if(fl(istate)%zHasMinimum) then
          write(out,'(F22.10)',advance='no') fl(istate)%Debar
        else
          write(out, '(a22)', advance='no') 'N.A.'
        endif
      enddo
      write(out,*)
      !
      write(out, '(A18)',advance='no') "Y00, cm-1="
      do istate=1,N
        if(fl(istate)%zHasMinimum) then
          write(out,'(F22.10)',advance='no') fl(istate)%Y00
        else
          write(out, '(a22)', advance='no') 'N.A.'
        endif
      enddo
      write(out,*)
      !
      write(out,*)
      write(out,'(A)') 'Approximate J=0 vibrational energy levels (no couplings) '
      write(out,'(A)') ' given by E(v, J=0) = V(re) + Y00 + we*(v+0.5) - we*xe*(v+0.5)^2'
      write(out,'(A18)') 'v'
      do i=0, 3
        write(out,'(I18)',advance='no') i
        do istate=1,N
          if(fl(istate)%zHasMinimum) then
            write(out,'(F22.10)',advance='no') fl(istate)%Y00+fl(istate)%V1+fl(istate)%we*(real(i,rk)+0.5_rk) - &
              fl(istate)%we*fl(istate)%xe*(real(i,rk)+0.5_rk)**2
          else
            write(out, '(a22)', advance='no') 'N.A.'
          endif
        enddo
        write(out,*)
      enddo
      write(out,*)
      write(out,'(a18)', advance='no') 'Spin ='
      do istate=1,N
        write(out,'(F22.1)',advance='no') fl(istate)%spini
      enddo
      write(out,*)
      write(out,'(a18)', advance='no') '|Lambda| ='
      do istate=1,N
        write(out,'(F22.1)',advance='no') real( fl(istate)%Lambda, rk)
      enddo
      write(out,*)
      write(out,'(a18)', advance='no') 'Physical J_min ='
      do istate=1,N
        write(out,'(F22.1)',advance='no') fl(istate)%Omega_min
      enddo
      write(out,*)
      write(out,*)
      write(out,'(A)') 'Approximate J=J_min vibrational-rotational energy levels (no couplings)'
      write(out,'(A)') ' given by E(v, J) = E(v, J=0) B0*J*(J+1)- ae*(v+0.5)*J*(J+1) - De*(J(J+1))^2'
      write(out,'(A18)') 'v'
      do i=0, 3
        write(out,'(I18)',advance='no') i
        do istate=1,N
          if(fl(istate)%zHasMinimum) then
            write(out,'(F22.10)',advance='no')  fl(istate)%Y00+fl(istate)%V1+fl(istate)%we*(real(i,rk)+0.5_rk) &
              -fl(istate)%we*fl(istate)%xe*(real(i,rk)+0.5_rk)**2             &
              +fl(istate)%B0*fl(istate)%Omega_min*(fl(istate)%Omega_min+1) &
              -fl(istate)%alphae*(real(i,rk)+0.5_rk)*fl(istate)%Omega_min* &
              (fl(istate)%Omega_min+1) &
              -fl(istate)%Debar*(fl(istate)%Omega_min*(fl(istate)%Omega_min+1))**2
          else
            write(out, '(a22)', advance='no') 'N.A.'
          endif
        enddo
        write(out,*)
      enddo
      !
      write(out,*)
      !
    end subroutine check_and_print_field
    !
    !
    ! This funciton finds a crossing point between tow PECs
    !
    function find_crossing_point_of_PECs(values_V1,values_V2,function_V1,function_V2) result(r)
      !
      real(rk),intent(in) :: values_V1(:),values_V2(:)
      procedure (fanalytic_fieldT),pointer,optional :: function_V1,function_V2
      !
      real(rk)               :: f1,f2,r_,r,r1,r2,diff
      integer(ik)            :: i
      !
      real(rk),parameter     :: threshold_V = 1e-4,threshold_r = 1e-9
      integer(ik),parameter  :: imax = 100
      !
      ! Here we assume that the second parameter in the analytic type is used for the equilibrium parameter
      !
      !re1 = poten(iref1)%value(2)
      !re2 = poten(iref2)%value(2)
      !
      r1 = grid%rmin
      r2 = grid%rmax
      !
      ! find crossing point between f1 and f2
      !
      if (r2<r1) then
        write(out,"(a,a,a,3f12.8)") 'r1>r2 error','find_crossing_point_of_PECs','r1,r2 = ',r1,r2
        stop 'r1>r2 error find_crossing_point_of_PECs'
      endif
      !
      i = 0
      !
      do
        !
        r_ = (r1+r2)*0.5_rk
        f1 =  function_V1(r_,values_V1)
        f2 =  function_V2(r_,values_V2)
        !
        if (f2>f1) then
          !
          r1 = r_
          !
        else
          !
          r2 = r_
          !
        endif
        !
        i = i + 1
        !
        diff = abs(f2-f1)
        !
        if (i==imax) exit
        if (abs(f2-f1)<threshold_V) exit
        if (abs(r2-r1)<threshold_r) exit
        !
        cycle
        !
      enddo
      !
      if (i==imax) then
        !
        write(out,"(a,a,a,2f18.9,2f19.12)") 'crossing error max imax','find_crossing_point_of_PECs','r1,r2,f1,f2 = ',r1,r2,f1,f2
        stop 'crossing error find_crossing_point_of_PECs imax reached'
        !
      endif
      !
      r  = r_
      !
    end function find_crossing_point_of_PECs
    !
    function get_field_ptr(iobj, ifld) result(fptr)
      integer(ik), intent(in) :: iobj, ifld
      type(fieldT), pointer :: fptr
      fptr => null()
      if (iobj < 1 .or. iobj > Nobjects) return
      if (ifld < 1 .or. ifld > fieldmap(iobj)%Nfields) return
      select case (iobj)
      case (1)
        fptr => poten(ifld)
      case (2)
        fptr => spinorbit(ifld)
      case (3)
        fptr => l2(ifld)
      case (4)
        fptr => lxly(ifld)
      case (5)
        fptr => spinspin(ifld)
      case (6)
        fptr => spinspino(ifld)
      case (7)
        fptr => bobrot(ifld)
      case (8)
        fptr => spinrot(ifld)
      case (9)
        fptr => diabatic(ifld)
      case (10)
        fptr => lambdaopq(ifld)
      case (11)
        fptr => lambdap2q(ifld)
      case (12)
        fptr => lambdaq(ifld)
      case (13)
        fptr => nac(ifld)
      case (14)
        fptr => bobvib(ifld)
      case (15)
        fptr => lambdam(ifld)
      case (16)
        fptr => lambdan(ifld)
      case (17)
        fptr => spinorbit_eta(ifld)
      case (18)
        fptr => spinspin_theta(ifld)
      case (21, 22, 23, 24, 25, 26, 27, 28)
        fptr => hfcc1(iobj - 20)%field(ifld)
      case (Nobjects-5)
        fptr => magnetrot(ifld)
      case (Nobjects-4)
        fptr => magnetictm(ifld)
      case (Nobjects-3)
        fptr => quadrupoletm(ifld)
      case (Nobjects-2)
        fptr => abinitio(ifld)
      case (Nobjects)
        fptr => dipoletm(ifld)
      end select
    end function get_field_ptr
    !
    subroutine update_linked_fields
      integer(ik) :: ipass, iobj, ifld, ip, nfld
      type(fieldT), pointer :: fsrc, fdst
      type(linkT), pointer :: flnk
      do ipass = 1, 2
        do iobj = 1, Nobjects
          if (iobj == Nobjects - 1) cycle
          nfld = fieldmap(iobj)%Nfields
          do ifld = 1, nfld
            fdst => get_field_ptr(iobj, ifld)
            if (.not.associated(fdst)) cycle
            if (.not.associated(fdst%link) .or. .not.associated(fdst%value)) cycle
            do ip = 1, fdst%Nterms
              flnk => fdst%link(ip)
              if (flnk%iobject /= 0) then
                fsrc => get_field_ptr(flnk%iobject, flnk%ifield)
                if (associated(fsrc)) then
                  if (associated(fsrc%value) .and. flnk%iparam >= 1 .and. flnk%iparam <= fsrc%Nterms) then
                    fdst%value(ip) = fsrc%value(flnk%iparam)
                  endif
                endif
              endif
            enddo
          enddo
        enddo
      enddo
    end subroutine update_linked_fields
    !
  end subroutine map_fields_onto_grid

  subroutine duo_j0(iverbose_,J_list_,enerout,quantaout,nenerout)
    !
    use accuracy
    use timer
    use input
    use lapack,only : lapack_syev,lapack_heev,lapack_syevr
    !
    implicit none
    !
    integer, parameter :: u1=102 ! unit for output file with J=0 energies
    integer, parameter :: u2=103 ! unit for output file with rovibronic energies
    !
    integer(ik),intent(in),optional  :: iverbose_
    !
    real(rk),intent(in),optional  :: J_list_(:) ! range of J values
    !
    real(rk),intent(out),optional  :: enerout(:,:,:)
    type(quantaT),intent(out),optional  :: quantaout(:,:,:)
    integer(ik),intent(out),optional  :: nenerout(:,:)
    !
    real(rk)                :: scale,sigma,omega,omegai,omegaj,spini,spinj,sigmaj,sigmai,jval
    integer(ik)             :: alloc,Ntotal,nmax,iterm,Nlambdasigmas,iverbose
    integer(ik)             :: ngrid,j,i,igrid
    integer(ik)             :: ilevel,mlevel,istate,imulti,ilambda,jlambda,jstate,jlevel,iobject
    integer(ik)             :: mterm,Nroots,tau_lambdai,irot,itau,isigmav_max,Nroots_i,Nroots_j
    integer(ik)             :: ilambda_,iL2,totalroots,ivib,jvib,v
    integer(ik)             :: istate_,nener_total
    real(rk)                :: f_l2,zpe
    real(rk)                :: sc, h12,f_rot,b_rot,epot,erot
    real(rk)                :: energy_,psipsi_t
    character(len=1)        :: rng,jobz,plusminus(2)=(/'+','-'/)
    real(rk)                :: vrange(2),veci(2,2),vecj(2,2),pmat(2,2),smat(2,2),maxcontr
    integer(ik)             :: irange(2),Nsym(2),jsym,isym,Nlevels,jtau,Nsym_,nJ,k,ipower,ipar,i1,i2
    integer(ik)             :: total_roots,irrep,jrrep
    real(rk),allocatable    :: eigenval(:),hmat(:,:),vec(:),vibmat(:,:),vibener(:),hsym(:,:)
    real(rk),allocatable    :: kinmat(:,:),kinmat1(:,:),kinmatcalc(:,:),vibmat_(:,:)
    real(rk),allocatable    :: LobAbs(:),LobWeights(:),LobDerivs(:,:)
    real(rk),allocatable    :: contrfunc(:,:),contrenergy(:),tau(:),J_list(:),Utransform(:,:,:),HmatxU(:,:),Hsym_(:,:)
    integer(ik),allocatable :: iswap(:),Nirr(:,:),ilevel2i(:,:),ilevel2isym(:,:),QNs(:)
    integer(ik),allocatable :: vib_count(:)
    type(quantaT),allocatable :: icontrvib(:),icontr(:)
    real(rk),allocatable    :: psi_vib(:),vec_t(:),vec0(:)
    integer(ik),allocatable :: ilambdasigmas_v_icontr(:,:)
    double precision,parameter :: alpha = 1.0d0,beta=0.0d0
    type(matrixT)              :: transform(2)
    type(fieldT),pointer       :: field,field_
    !
    real(ark),allocatable      :: psipsi_ark(:)
    !real(rk),allocatable       :: psipsi(:)
    real(rk),allocatable       :: mu_rr(:)
    !real(rk),allocatable      :: contrfunc_rk(:,:),vibmat_rk(:,:),matelem_rk(:,:),grid_rk(:)
    character(len=cl)          :: filename,ioname
    integer(ik)                :: iunit,vibunit,imaxcontr,i0,imaxcontr_,mterm_,iroot,jroot,iomega_,jomega_
    !
    real(rk)                   :: psi1,psi2,amplit1,amplit2,amplit3,diff,sum_wv,rhonorm,energy_unbound_sqrsqr,sum_wv_average
    integer(ik)                :: npoints_last,icount_max,ipoint_first
    !
    ! Lambda-Sigma-> State-Omega contraction
    integer(ik) :: lambda_max,multi_max,lambda_min,iomega,Nomega_states
    integer(ik) :: Nlambdasigmas_max
    integer(ik) :: Nspins,Ndimen,jomega
    real(rk)    :: omega_min,omega_max,spin_min,r_exp
    logical     :: bound_state = .true.,check_symmetry=.false.
    !
    type(contract_solT),allocatable :: contracted(:,:)
    integer(ik),allocatable         :: ilabel_omega(:)  ! label (dominant) channel of each Omega-contracted function
    integer(ik)                     :: ilevel_c,jlevel_c,ioff,joff,ilabel
    real(rk),allocatable            :: vect_i(:),vect_j(:)
    real(rk),allocatable            :: nacmat_(:,:),bobvibmat_(:,:),kinmatcalc_(:,:)
    double precision,parameter :: alpha_ = 1.0d0,beta_=0.0d0,beta_1=1.0d0,alpha_minus = -1.0d0
    real(rk),allocatable  :: threej(:,:,:,:,:)
    integer(ik) :: ispin,jspin,idelta,nDeltaS,Nspin_max,jmulti,igamma
    logical      :: integer_spin = .true.
    real(rk) :: spin_i,spin_j,sigma_i,sigma_j
    type(quantaT),pointer  :: quanta_state
    character(len=130) :: fmt_ !format for I/O specification
    !
    ! open file for later (if option is set)
    if (job%print_rovibronic_energies_to_file ) &
      open(unit=u2, file='rovibronic_energies.dat',status='replace',action='write')
    !
    !
    ! define verbose level
    !
    iverbose = verbose
    if (present(iverbose_)) iverbose = iverbose_
    !
    ! define the range of the angular momentum
    !
    if (present(J_list_)) then
      !
      nJ = size(J_list_)
      !
      allocate(J_list(nJ),stat=alloc)
      !
      if (associated(job%j_list)) deallocate(job%j_list)
      !
      allocate(job%j_list(nJ),stat=alloc)
      !
      J_list(1:nJ) = J_list_(1:nJ)
      job%J_list(1:nJ) = J_list(1:nJ)
      !
    else
      !
      nJ = size(job%J_list)
      allocate(J_list(nJ),stat=alloc)
      !
      J_list = job%J_list
      !
    endif
    Jmax = maxval(J_list)
    Jmin = minval(J_list)
    !
    if (iverbose>=4) call TimerStart('Map on grid')
    !
    ! Here we map all fields onto the same grid
    call map_fields_onto_grid(iverbose)
    !
    if (iverbose>=4) call TimerStop('Map on grid')
    !
    ! mapping grid
    !
    scale = amass/aston
    !
    h12 = 12.0_rk*hstep**2
    sc  = h12*scale
    !
    b_rot = aston/amass
    !
    ngrid = grid%npoints
    !
    ! First solve and contract the J=0,Sigma=0,Spin=0 problem and then use
    ! the corresponding eigenfunctions as basis set for the main hamiltonian.
    ! For this we use the vibrational hamiltonian + the L2(R) part.
    !
    if (iverbose>=3) write(out,'(/"Construct the J=0 matrix")')
    if (iverbose>=3) write(out,"(a)") 'Solving one-dimentional Schrodinger equations using : ' // trim(solution_method)
    !
    allocate(psipsi_ark(ngrid),stat=alloc)
    call ArrayStart('psipsi_ark',alloc,size(psipsi_ark),kind(psipsi_ark))
    !
    if (mod(nint(2.0_rk*J_list(nJ)+1.0_rk),2)/=1) integer_spin = .false.
    !
    Nspin_max = nint(spin_max)
    if (.not.integer_spin) Nspin_max = nint(spin_max-0.5_rk)
    multi_max = nint(2.0_rk*spin_max)+1
    !
    allocate(threej(0:Nspin_max,2,0:Nspin_max,1:multi_max,-2:2), stat = alloc)
    if (alloc /= 0) stop 'duo_j0 allocation error: threej - out of memory'
    !
    threej = 0
    !
    do ispin = 0,Nspin_max
       spin_i = real(ispin,rk)
       if (.not.integer_spin) spin_i = spin_i + 0.5_rk
       !
       do jspin = 0, Nspin_max
         spin_j = real(jspin,rk)
         if (.not.integer_spin) spin_j = spin_j + 0.5_rk
         !
         do nDeltaS = 1,2
         !
         if ( nDeltaS<abs(nint(spin_j - spin_i)).or.nDeltaS>(nint(spin_j + spin_i)) ) cycle
           !
           do imulti = 1,nint(2.0_rk*spin_i)+1
             !
             sigma_i = -spin_i+real(imulti-1,ik)
             !
             do idelta = -nDeltaS,+nDeltaS
               !
               sigma_j = sigma_i+real(idelta,rk)
               if (sigma_j<-spin_j.or.sigma_j>spin_j) cycle
               jmulti = nint(spin_j+1.0_rk+sigma_j)
               !
               threej(ispin,nDeltaS,jspin,imulti,nint(sigma_j-sigma_i)) = three_j(spin_i,real(nDeltaS,rk),spin_j,sigma_i,sigma_j-sigma_i,-sigma_j)
               !
             enddo
             !
           enddo
           !
        enddo
      enddo
    enddo   
    !
    !do i = 1,ngrid
    !  grid_rk(i) = 0.7_rk+(3.0_rk-.7_rk)/real(ngrid-1,rk)*real(i-1,rk)
    !enddo
    !
    if (iverbose>=4) call TimerStart('Solve vibrational part')
    !
    ! this will count all vibrational energies obtained for different istates
    totalroots = 0
    !
    zpe = 0
    !
    select case (job%contraction)
      !
    case default
      !
      write(out,"('Error: contraction',a,' not implemented')") trim(job%contraction)
      stop 'Error: contraction is not implemented'
      !
    case ("OMEGA")
      !
      if (action%intensity) then
        write(out,'(/a)') "Warning: INTENSITIES the OMEGA contraction is under development"
        !stop "Error: INTENSITIES have not been implemented for the OMEGA contraction"
      endif
      !
      if (iverbose>=5) then
        write(out,'(/a)') "The Omega (adiabatic) representaion is under development."
        write(out,'(a)') "It is currently working only with PES, SO and Lx, other fields are being added."
        write(out,'(a)') "Please reported any bugs to Sergey Yurchenko"
      endif
      !
      ! Lobatto DVR: Lobatto abscissas, weights and derivatives of the Lobatto shape functions; computed once here
      ! and used for the kinetic energy and derivative (NAC) matrices and in the checkpoints, as in the VIB case
      !
      if (trim(solution_method)=="LOBATTO") then
        !
        if (grid%nsub/=6) then
          write(out,"('Error: SOLUTIONMETHOD LOBATTO requires the Lobatto grid (type 6)')")
          stop 'Error: SOLUTIONMETHOD LOBATTO requires the Lobatto grid (type 6)'
        endif
        !
        allocate(LobAbs(ngrid),LobWeights(ngrid),LobDerivs(ngrid,ngrid),stat=alloc)
        call ArrayStart('LobAbs',alloc,size(LobAbs),kind(LobAbs))
        call ArrayStart('LobWeights',alloc,size(LobWeights),kind(LobWeights))
        call ArrayStart('LobDerivs',alloc,size(LobDerivs),kind(LobDerivs))
        !
        call LobattoAbsWeights(LobAbs,LobWeights,ngrid,grid%rmin,grid%rmax)
        call derLobattoMat(LobDerivs,ngrid-2,LobAbs,LobWeights)
        !
      endif
      !
      multi_max = 1
      lambda_max = 0
      lambda_min = 10000
      !
      do istate = 1,nestates
        !
        multi_max = max(poten(istate)%multi,multi_max)
        lambda_max = max(poten(istate)%lambda,lambda_max)
        lambda_min = min(poten(istate)%lambda,lambda_min)
        !
      enddo
      !
      iomega = 0
      omega_min = 10000
      omega_max = -10000
      !
      do jlambda = lambda_min,lambda_max
        !
        do itau = 0,min(jlambda,1)
          !
          ilambda = (-1)**itau*jlambda
          !
          sigma = -real(multi_max-1,rk)*0.5_rk    !set sigma to -Smax (its most negative possible value)
          if ( sigma == -0.0_rk) sigma = +0.0_rk  !if sigma=0 use `positive signed' zero (for consistency across compilers)
          !
          do imulti = 1,multi_max
            !
            iomega = iomega + 1
            omega = sigma+ilambda
            !
            omega_min = min(omega_min,omega)
            omega_max = max(omega_max,omega)
            !
            sigma = sigma + 1.0_rk
            !
          enddo
          !
        enddo
        !
      enddo
      !
      if (abs(omega_min+omega_max)>small_) stop 'Something wrong with omega_min+omega_max'
      !
      Nomegas = nint(2.0_rk*omega_max)+1
      !
      ! count omega states
      Nomega_states = 0
      Nlambdasigmas_max = 0
      omega = omega_min - 1.0_rk
      !
      do iomega=1,Nomegas
        !
        omega = omega + 1.0_rk
        !
        call define_quanta_bookkeeping_Omega(0,omega,Nestates,Nlambdasigmas)
        Nomega_states = Nomega_states + Nlambdasigmas
        Nlambdasigmas_max = max(Nlambdasigmas,Nlambdasigmas_max)
        !
      enddo
      !
      Nspins = nint(real(multi_max-1,rk)*0.5_rk)
      !
      allocate(Omega_grid(Nomegas),stat=alloc)
      if (alloc/=0) stop 'Omega_grid cannot be allocated'
      !
      ! counter iLplus_Omega
      allocate(iLplus_omega(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
      call ArrayStart('iLplus_omega',alloc,size(iLplus_omega),kind(iLplus_omega))
      iLplus_omega = 0
      !
      ! counter iSplus_omega
      allocate(iSplus_omega(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
      call ArrayStart('iSplus_omega',alloc,size(iSplus_omega),kind(iSplus_omega))
      iSplus_omega = 0
      !
      ! counter iSplus_omega
      allocate(NSplus_omega_each(Nomegas,Nomegas),stat=alloc)
      call ArrayStart('NSplus_omega_each',alloc,size(NSplus_omega_each),kind(NSplus_omega_each))
      NSplus_omega_each = 0
      !
      ! counter iSR_omega
      allocate(iSR_omega(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
      call ArrayStart('iSR_omega',alloc,size(iSR_omega),kind(iSR_omega))
      iSR_omega = 0
      !
      ! counter iBob_omega
      allocate(iBob_omega(Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
      call ArrayStart('iBob_omega',alloc,size(iBob_omega),kind(iBob_omega))
      iBob_omega = 0
      !
      ! counter ip2q_omega
      allocate(ip2q_omega(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
      call ArrayStart('ip2q_omega',alloc,size(ip2q_omega),kind(ip2q_omega))
      ip2q_omega = 0
      !
      ! counter iQ_omega
      allocate(iQ_omega(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
      call ArrayStart('iQ_omega',alloc,size(iQ_omega),kind(iQ_omega))
      iQ_omega = 0
      !
      ! counter iBRot_omega
      allocate(iBRot_omega(Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
      call ArrayStart('iBRot_omega',alloc,size(iBRot_omega),kind(iBRot_omega))
      iBRot_omega = 0
      !
      ! counter iKin_omega
      allocate(iKin_omega(Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
      call ArrayStart('iKin_omega',alloc,size(iKin_omega),kind(iKin_omega))
      iKin_omega = 0
      !
      ! counter iNAC_omega
      allocate(iNAC_omega(Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
      call ArrayStart('iNAC_omega',alloc,size(iNAC_omega),kind(iNAC_omega))
      iNAC_omega = 0
      !
      ! counter iDiab_omega
      allocate(iDiab_omega(Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
      call ArrayStart('iDiab_omega',alloc,size(iDiab_omega),kind(iDiab_omega))
      iDiab_omega = 0
      !
      ! counter iDipole_omega
      allocate(iDipole_omega(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
      call ArrayStart('iDipole_omega',alloc,size(iDipole_omega),kind(iDipole_omega))
      iDipole_omega = 0
      !
      Nomega_states = 0
      omega = omega_min-1.0_rk
      !
      if (iverbose>=4) write(out,'(/"Sigma-Omega basis set:")')
      if (iverbose>=4) write(out,'(/"     i   state   spin    sigma lambda   omega")')
      !
      do iomega=1,Nomegas
        !
        omega = omega + 1.0_rk
        !
        call define_quanta_bookkeeping_Omega(iverbose,omega,Nestates,Nlambdasigmas)
        !
        allocate(Omega_grid(iomega)%energy(Nlambdasigmas,ngrid),&
                 Omega_grid(iomega)%vector(Nlambdasigmas,Nlambdasigmas,ngrid),&
                 Omega_grid(iomega)%mat(Nlambdasigmas,Nlambdasigmas),stat=alloc)
        call ArrayStart('omegamat_grid',alloc,size(Omega_grid(iomega)%energy),kind(Omega_grid(iomega)%energy))
        call ArrayStart('omegamat_grid',alloc,size(Omega_grid(iomega)%vector),kind(Omega_grid(iomega)%vector))
        call ArrayStart('omegamat_grid',alloc,size(Omega_grid(iomega)%mat),kind(Omega_grid(iomega)%mat))
        allocate(Omega_grid(iomega)%qn(Nlambdasigmas),stat=alloc)
        if (alloc/=0) stop 'Omega_grid(iomega)%qn cannot be allocated'
        allocate(Omega_grid(iomega)%basis(Nlambdasigmas),stat=alloc)
        if (alloc/=0) stop 'Omega_grid(iomega)%basis cannot be allocated'
        !
        Omega_grid(iomega)%Nstates = Nlambdasigmas
        Omega_grid(iomega)%omega = omega
        !
        do i = 1,Nlambdasigmas
          !
          Nomega_states = Nomega_states + 1
          Omega_grid(iomega)%basis(i)%istate = quanta(i)%istate
          Omega_grid(iomega)%basis(i)%name = trim(quanta(i)%name)
          Omega_grid(iomega)%basis(i)%sigma = quanta(i)%sigma
          Omega_grid(iomega)%basis(i)%ilambda = quanta(i)%ilambda
          Omega_grid(iomega)%basis(i)%spin = quanta(i)%spin
          Omega_grid(iomega)%basis(i)%omega = omega
          Omega_grid(iomega)%basis(i)%ilevel = i
          !
        enddo
        !
      enddo
      !
      ! Grid independent Splus-spin matrix
      !
      Nspins = nint(real(multi_max-1,rk)*0.5_rk)
      !
      spin_min = 0
      if (mod(nint(2.0_rk*multi_max+1.0_rk),2)==1) spin_min = 0.5
      !
      ! count and creat Lplus_omega object from lxly
      !
      ! Lplus/Lminus
      !
      ! count coupling
      call L_omega_create(NLplus_omega,onlycount=.true.)
      !
      if (NLplus_omega/=0.and..not.fields_allocated) then
        !
        allocate(L_omega_obj(NLplus_omega),stat=alloc)
        if (alloc/=0) stop 'L_omega_obj cannot be allocated'
        !
        do i = 1,NLplus_omega
          L_omega_obj(i)%type = "grid"
          L_omega_obj(i)%name = "L+ Omega obj"
          allocate(L_omega_obj(i)%gridvalue(ngrid),stat=alloc)
          call ArrayStart("L+ Omega obj",alloc,ngrid,kind(L_omega_obj(i)%gridvalue))
          L_omega_obj(i)%gridvalue = 0
        enddo
        !
        call L_omega_create(NLplus_omega,onlycount=.false.)
        !
        allocate(L_omega_tot(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
        if (alloc/=0) stop 'Lomega_tot cannot be allocated'
        !
        L_omega_tot(:,:,:,:)%Nterms = 0
        !
      endif
      !
      ! count the number of different Splus objects
      !
      call S_omega_create(NSplus_omega,onlycount=.true.)
      !
      if (NSplus_omega/=0.and..not.fields_allocated) then
        !
        allocate(S_omega_obj(NSplus_omega),stat=alloc)
        if (alloc/=0) stop 'S_omega_obj cannot be allocated'
        !
        do i = 1,NSplus_omega
          S_omega_obj(i)%type = "grid"
          S_omega_obj(i)%name = "S+ Omega obj"
          allocate(S_omega_obj(i)%gridvalue(ngrid),stat=alloc)
          call ArrayStart("S+ Omega obj",alloc,ngrid,kind(S_omega_obj(i)%gridvalue))
          S_omega_obj(i)%gridvalue = 0
        enddo
        !
        call S_omega_create(NSplus_omega,onlycount=.false.)
        !
        allocate(S_omega_tot(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
        if (alloc/=0) stop 'S_omega_tot cannot be allocated'
        !
        S_omega_tot(:,:,:,:)%Nterms = 0
        !
      endif
      !
      ! count the number of different SR objects
      !
      call SR_omega_create(NSR_omega,onlycount=.true.)
      !
      if (NSR_omega/=0.and..not.fields_allocated) then
        !
        allocate(SR_omega_obj(NSR_omega),stat=alloc)
        if (alloc/=0) stop 'SR_omega_obj cannot be allocated'
        !
        do i = 1,NSR_omega
          SR_omega_obj(i)%type = "grid"
          SR_omega_obj(i)%name = "SR Omega obj"
          allocate(SR_omega_obj(i)%gridvalue(ngrid),stat=alloc)
          call ArrayStart("SR Omega obj",alloc,ngrid,kind(SR_omega_obj(i)%gridvalue))
          SR_omega_obj(i)%gridvalue = 0
        enddo
        !
        call SR_omega_create(NSR_omega,onlycount=.false.)
        !
        allocate(SR_omega_tot(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
        if (alloc/=0) stop 'SR_omega_tot cannot be allocated'
        !
        SR_omega_tot(:,:,:,:)%Nterms = 0
        !
      endif
      !
      ! count the number of different BOB objects
      !
      call BOB_omega_create(NBob_omega,onlycount=.true.)
      !
      if (NBob_omega/=0.and..not.fields_allocated) then
        !
        allocate(BOB_omega_obj(NBOB_omega),stat=alloc)
        if (alloc/=0) stop 'bob_omega_obj cannot be allocated'
        !
        do i = 1,NBob_omega
          Bob_omega_obj(i)%type = "grid"
          Bob_omega_obj(i)%name = "BOB Omega obj"
          allocate(bob_omega_obj(i)%gridvalue(ngrid),stat=alloc)
          call ArrayStart("BOB Omega obj",alloc,ngrid,kind(bob_omega_obj(i)%gridvalue))
          bob_omega_obj(i)%gridvalue = 0
        enddo
        !
        call Bob_omega_create(NBob_omega,onlycount=.false.)
        !
        allocate(BOB_omega_tot(Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
        if (alloc/=0) stop 'BOB_omega_tot cannot be allocated'
        !
        BOB_omega_tot(:,:,:)%Nterms = 0
        !
      endif
      !
      ! count the number of different p2q objects
      !
      call P2Q_omega_create(Np2q_omega,onlycount=.true.)
      !
      if (Np2q_omega/=0.and..not.fields_allocated) then
        !
        allocate(p2q_omega_obj(Np2q_omega),stat=alloc)
        if (alloc/=0) stop 'p2q_omega_obj cannot be allocated'
        !
        do i = 1,Np2q_omega
          p2q_omega_obj(i)%type = "grid"
          p2q_omega_obj(i)%name = "P2Q Omega obj"
          allocate(p2q_omega_obj(i)%gridvalue(ngrid),stat=alloc)
          call ArrayStart("P2Q Omega obj",alloc,ngrid,kind(p2q_omega_obj(i)%gridvalue))
          p2q_omega_obj(i)%gridvalue = 0
        enddo
        !
        call P2Q_omega_create(Np2q_omega,onlycount=.false.)
        !
        allocate(P2Q_omega_tot(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
        if (alloc/=0) stop 'P2Q_omega_tot cannot be allocated'
        !
        P2Q_omega_tot(:,:,:,:)%Nterms = 0
        !
      endif
      !
      ! count the number of different p2q objects
      !
      call Q_omega_create(Nq_omega,onlycount=.true.)
      !
      if (Nq_omega/=0.and..not.fields_allocated) then
        !
        allocate(q_omega_obj(Nq_omega),stat=alloc)
        if (alloc/=0) stop 'q_omega_obj cannot be allocated'
        !
        do i = 1,Nq_omega
          q_omega_obj(i)%type = "grid"
          q_omega_obj(i)%name = "Q Omega obj"
          allocate(q_omega_obj(i)%gridvalue(ngrid),stat=alloc)
          call ArrayStart("Q Omega obj",alloc,ngrid,kind(q_omega_obj(i)%gridvalue))
          q_omega_obj(i)%gridvalue = 0
        enddo
        !
        call Q_omega_create(Nq_omega,onlycount=.false.)
        !
        allocate(Q_omega_tot(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
        if (alloc/=0) stop 'Q_omega_tot cannot be allocated'
        !
        Q_omega_tot(:,:,:,:)%Nterms = 0
        !
      endif
      !
      ! count the number of different BRot objects
      ! we probably don't need this field 
      call Brot_omega_create(NBRot_omega,onlycount=.true.)
      !
      if (NBRot_omega/=0.and..not.fields_allocated) then
        !
        allocate(BRot_omega_obj(NBRot_omega),stat=alloc)
        if (alloc/=0) stop 'BRot_omega_obj cannot be allocated'
        !
        do i = 1,NBRot_omega
          BRot_omega_obj(i)%type = "grid"
          BRot_omega_obj(i)%name = "BRot Omega obj"
          allocate(BRot_omega_obj(i)%gridvalue(ngrid),stat=alloc)
          call ArrayStart("BRot Omega obj",alloc,ngrid,kind(BRot_omega_obj(i)%gridvalue))
          BRot_omega_obj(i)%gridvalue = 0
        enddo
        !
        call Brot_omega_create(NBRot_omega,onlycount=.false.)
        !
        allocate(BRot_omega_tot(Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
        if (alloc/=0) stop 'BRot_omega_tot cannot be allocated'
        !
        BRot_omega_tot(:,:,:)%Nterms = 0
        !
      endif
      !
      ! count the number of different NAC objects
      !
      call NAC_omega_create(NNAC_omega,onlycount=.true.)
      !
      if (NNAC_omega/=0.and..not.fields_allocated) then
        !
        allocate(NAC_omega_obj(NNAC_omega),stat=alloc)
        if (alloc/=0) stop 'NAC_omega_obj cannot be allocated'
        !
        do i = 1,NNAC_omega
          NAC_omega_obj(i)%type = "grid"
          NAC_omega_obj(i)%name = "NAC Omega obj"
          allocate(NAC_omega_obj(i)%gridvalue(ngrid),stat=alloc)
          call ArrayStart("NAC Omega obj",alloc,ngrid,kind(NAC_omega_obj(i)%gridvalue))
          NAC_omega_obj(i)%gridvalue = 0
        enddo
        !
        call NAC_omega_create(NNAC_omega,onlycount=.false.)
        !
        allocate(Nac_omega_tot(Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
        if (alloc/=0) stop 'Nac_omega_tot cannot be allocated'
        !
        Nac_omega_tot(:,:,:)%Nterms = 0
        !
      endif
      !
      ! count the number of different NAC objects
      !
      call Diab_omega_create(NDiab_omega,onlycount=.true.)
      !
      if (NDiab_omega/=0.and..not.fields_allocated) then
        !
        allocate(Diab_omega_obj(NDiab_omega),stat=alloc)
        if (alloc/=0) stop 'Diab_omega_obj cannot be allocated'
        !
        do i = 1,NDiab_omega
          Diab_omega_obj(i)%type = "grid"
          Diab_omega_obj(i)%name = "Diab Omega obj"
          allocate(Diab_omega_obj(i)%gridvalue(ngrid),stat=alloc)
          call ArrayStart("NAC Omega obj",alloc,ngrid,kind(Diab_omega_obj(i)%gridvalue))
          Diab_omega_obj(i)%gridvalue = 0
        enddo
        !
        call Diab_omega_create(NDiab_omega,onlycount=.false.)
        !
        allocate(Diab_omega_tot(Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
        if (alloc/=0) stop 'Diabat_omega_tot cannot be allocated'
        !
        Diab_omega_tot(:,:,:)%Nterms = 0
        !
      endif      
      !
      ! count the number of different Dipole objects
      !
      call Dipole_omega_create(NDipole_omega,onlycount=.true.)
      !
      if (NDipole_omega/=0.and..not.fields_allocated) then
        !
        allocate(Dipole_omega_obj(NDipole_omega),stat=alloc)
        if (alloc/=0) stop 'Dipole_omega_obj cannot be allocated'
        !
        do i = 1,NDipole_omega
          Dipole_omega_obj(i)%type = "grid"
          Dipole_omega_obj(i)%name = "Dipole Omega obj"
          allocate(Dipole_omega_obj(i)%gridvalue(ngrid),stat=alloc)
          call ArrayStart("NAC Omega obj",alloc,ngrid,kind(Dipole_omega_obj(i)%gridvalue))
          Dipole_omega_obj(i)%gridvalue = 0
        enddo
        !
        call Dipole_omega_create(NDipole_omega,onlycount=.false.)
        !
        allocate(Dipole_omega_tot(Nomegas,Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
        if (alloc/=0) stop 'Dipole_omega_tot cannot be allocated'
        !
        Dipole_omega_tot(:,:,:,:)%Nterms = 0
        !
      endif            
      !
      ! Diagonalise the PECs+SOCs+couplings and transform all other curves to the Omega representation
      !
      ! Copy the PECs+SOCs+couplings to the Omega representation
      !
      if (trim(solution_method)=="LOBATTO") then
        call Transform_Sigma_Lambda_to_Omega_representation(iverbose,sc,Nlambdasigmas_max,Nomega_states,&
                                                            LobWeights=LobWeights,LobDerivs=LobDerivs)
      else
        call Transform_Sigma_Lambda_to_Omega_representation(iverbose,sc,Nlambdasigmas_max,Nomega_states)
      endif
      !
      deallocate(iLPlus_omega,iSPlus_omega,iSR_omega,iBob_omega,ip2q_omega,iQ_omega,iKin_omega,iBRot_omega,&
                 iNAC_omega,iDiab_omega,iDipole_omega,NSplus_omega_each)
      call ArrayStop('iLplus_omega')
      call ArrayStop('iSplus_omega')
      call ArrayStop('iSR_omega')
      call ArrayStop('iBob_omega')
      call ArrayStop('ip2q_omega')
      call ArrayStop('iQ_omega')
      call ArrayStop('iBRot_omega')
      call ArrayStop('iKin_omega')
      call ArrayStop('iNAC_omega')
      call ArrayStop('iDiab_omega')
      call ArrayStop('iDipole_omega')
      !
      call ArrayStop('NSplus_omega_each')
      !
      ! print out some fields in the new Omega reprsentation
      !
      call Print_fileds_in_Omega_representation(iverbose,Nomega_states)
      !
      ! Eigensolve the vibrational problem for individual omega states
      !
      allocate(contracted(Nomegas,Nlambdasigmas_max))
      !
      do iomega=1,Nomegas
        !
        Nlambdasigmas = omega_grid(iomega)%Nstates
        do ilevel = 1,Nlambdasigmas
          !
          ! for the coupled Omega basis set the (multi-channel) contracted functions are allocated by the solver
          if (job%omega_coupled) then
            contracted(iomega,ilevel)%Ndimen = 0
            cycle
          endif
          !
          Ndimen = ngrid
          contracted(iomega,ilevel)%Ndimen = Ndimen
          !
          allocate(contracted(iomega,ilevel)%vector(Ndimen,Ndimen),contracted(iomega,ilevel)%energy(Ndimen),&
                   contracted(iomega,ilevel)%ilevel(Ndimen),stat=alloc)
          call ArrayStart('contracted%vector',alloc,size(contracted(iomega,ilevel)%vector),kind(contracted(iomega,ilevel)%vector))
          call ArrayStart('contracted%energy',alloc,size(contracted(iomega,ilevel)%energy),kind(contracted(iomega,ilevel)%energy))
          call ArrayStart('contracted%ilevel',alloc,size(contracted(iomega,ilevel)%ilevel),kind(contracted(iomega,ilevel)%ilevel))
          !
        enddo
        !
      enddo
      !
      allocate(contrenergy(ngrid*Nomega_states),stat=alloc)
      call ArrayStart('contrenergy',alloc,size(contrenergy),kind(contrenergy))
      !
      !allocate(contrfunc(ngrid,ngrid*Nomega_states),stat=alloc)
      !call ArrayStart('contrfunc',alloc,size(contrfunc),kind(contrfunc))
      !
      allocate(icontrvib(ngrid*Nomega_states),stat=alloc)
      call ArrayStart('icontrvib',alloc,size(icontrvib)*(14+5*2),kind(iomega))
      !
      allocate(ilabel_omega(ngrid*Nomega_states),stat=alloc)
      call ArrayStart('ilabel_omega',alloc,size(ilabel_omega),kind(ilabel_omega))
      ilabel_omega = 1
      !
      if (job%omega_coupled) then
        !
        ! The J=0 vibrational basis set from the coupled-channel problem for each Omega (adiabatic Omega-PECs + NACs + DBOC).
        ! The contracted functions are multi-channel functions, labelled by their dominant channel (ilabel_omega);
        ! they all are assigned to the pseudo-channel ilevel=1 in the rovibronic basis set.
        !
        if (trim(solution_method)=="LOBATTO") then
          call Solve_vibrational_problem_for_Omega_states_coupled(iverbose,ngrid,Nomega_states,sc,totalroots,icontrvib,&
                                                                  contrenergy,Nlambdasigmas_max,contracted,ilabel_omega,&
                                                                  LobWeights=LobWeights,LobDerivs=LobDerivs)
        else
          call Solve_vibrational_problem_for_Omega_states_coupled(iverbose,ngrid,Nomega_states,sc,totalroots,icontrvib,&
                                                                  contrenergy,Nlambdasigmas_max,contracted,ilabel_omega)
        endif
        !
      else
        !
        if (trim(solution_method)=="LOBATTO") then
          call Solve_vibrational_problem_for_Omega_states_independently(iverbose,ngrid,Nomega_states,sc,totalroots,icontrvib,&
                                                                        contrenergy,Nlambdasigmas_max,contracted,&
                                                                        LobWeights=LobWeights,LobDerivs=LobDerivs)
        else
          call Solve_vibrational_problem_for_Omega_states_independently(iverbose,ngrid,Nomega_states,sc,totalroots,icontrvib,&
                                                                        contrenergy,Nlambdasigmas_max,contracted)
        endif
        !
        ilabel_omega(1:totalroots) = icontrvib(1:totalroots)%ilevel
        !
      endif
      !
      ! Now we need to compute all vibrational matrix elements of all field of the Hamiltonian, except for the potentials V,
      ! which together with the vibrational kinetic energy operator are diagonal on the contracted basis developed
      !
      ! allocate arrays for matrix elements for all hamiltonian fields
      !
      ! introducing a new field for the centrifugal matrix
      !
      !
      nroots = totalroots
      !
      ! Contracted functions on the grid (also needed for the reduced densities, e.g. for the bound/unbound filter).
      ! For the coupled Omega basis set all channel components of the multi-channel functions are kept,
      ! contrfunc((ichannel-1)*ngrid+igrid,i), ichannel=1..Nlambdasigmas_max (zero for the missing channels)
      !
      vibrational_Nchannels = 1
      if (job%omega_coupled) vibrational_Nchannels = Nlambdasigmas_max
      !
      if (job%IO_eigen=='SAVE'.or.job%IO_density=='SAVE'.or.trim(job%basis_set)=='KEEP') then
        !
        allocate(contrfunc(ngrid*vibrational_Nchannels,totalroots),stat=alloc)
        call ArrayStart('contrfunc',alloc,1_ik,kind(contrfunc),size(contrfunc,kind=hik))
        !
        contrfunc = 0
        !
        do i = 1,totalroots
          !
          iroot = icontrvib(i)%iroot
          ilevel = icontrvib(i)%ilevel
          iomega = icontrvib(i)%iomega
          !
          if (job%omega_coupled) then
            Ndimen = Omega_grid(iomega)%Nstates*ngrid
            contrfunc(1:Ndimen,i) = contracted(iomega,1)%vector(1:Ndimen,iroot)
          else
            contrfunc(:,i) =   contracted(iomega,ilevel)%vector(:,iroot)
          endif
          !
        enddo
        !
      endif
      !
      if (.not.fields_allocated) then
        allocate(brot(1),stat=alloc)
      endif
      !
      allocate(vect_i(ngrid),vect_j(ngrid),stat=alloc)
      call ArrayStart('vect_ij',alloc,size(vect_i),kind(vect_i))
      call ArrayStart('vect_ij',alloc,size(vect_j),kind(vect_j))
      !
      ! only needed if NACs are present
      if (NNAC_omega>0) then
        !
        if (iverbose>=4) call TimerStart('Compute kinmat1 nac')
        !
        allocate(kinmat(ngrid,ngrid),stat=alloc)
        call ArrayStart('kinmat',alloc,size(kinmat),kind(kinmat))
        !
        allocate(kinmat1(Ngrid,Ngrid),kinmatcalc(Ngrid,Ngrid),stat=alloc)
        call ArrayStart('kinmat1',alloc,2_ik*size(kinmat1),kind(kinmat1))
        !
        if (trim(solution_method)=="LOBATTO") then
          call kinetic_energy_grid_points(ngrid,kinmat,kinmat1,LobWeights=LobWeights,LobDerivs=LobDerivs)
        else
          call kinetic_energy_grid_points(ngrid,kinmat,kinmat1)
        endif
        !
        if (iverbose>=4) call TimerStop('Compute kinmat1 nac')
        !
      endif      
      !
      do iobject = 1,10
        !
        select case (iobject)
          !
        case (1)
          Nmax = NLplus_omega
        case (2)
          Nmax = NSplus_omega
        case (3)
          Nmax = NSR_omega
        case (4)
          Nmax = NBob_omega
        case (5)
          Nmax = Np2q_omega
        case (6)
          Nmax = Nq_omega
        case (7)
          !
          Nmax = NBrot_omega
          !
          !field => brot(1)
          !field%name = 'BROT'
          !if (.not.fields_allocated) then
          !  allocate(field%gridvalue(ngrid),stat=alloc)
          !  call ArrayStart(field%name,alloc,size(field%gridvalue),kind(field%gridvalue))
          !endif
          !field%gridvalue(:) = b_rot/r(:)**2*sc
          !Nmax = 1
        case (8)
          !
          Nmax = NDipole_omega
          !
          if ( action%intensity.and.Nmax<=0 ) then
            !
            write(out,'(/"Error: No dipoles are given for intensity calculations")')
            write(out,"('Provide dipoles or switch off INTENSITY')")
            stop 'Error: No dipoles are given for intensity calculations'
            !
          endif
          !
          if ( action%intensity.and.iverbose>=3.and.intensity%tdm ) then
            !
            write(out,'(/"Vibrational transition moments: ")')
            write(out,"(A13,6x,A2,5x,a13,8x,a5)") 'State,i,v,Omega','TM', 'State,i,v,Omega', 'Value'
            !
          endif
          !
        case (9)
          Nmax = NNAC_omega
        case (10)
          Nmax = NDiab_omega
        case default
          Nmax = 0
        end select
        !
        do iterm = 1,Nmax
          !
          isigmav_max = 1 ! permuations (account for -omega where omega is the component from the input, only needed for L and S)
          !
          select case (iobject)
            !
          case (1)
            field => L_omega_obj(iterm)
            field%gridvalue(:) = field%gridvalue(:)*b_rot/r(:)**2*sc
            isigmav_max = 1
            !
            iomega  = field%iomega 
            jomega  = field%jomega 
            !
            ilevel  = field%ilevel
            jlevel  = field%jlevel
            !
            field_ => L_omega_tot(iomega,jomega,ilevel,jlevel)
            !
          case (2)
            field => S_omega_obj(iterm)
            field%gridvalue(:) = field%gridvalue(:)*b_rot/r(:)**2*sc
            !
            iomega  = field%iomega 
            jomega  = field%jomega 
            !
            ilevel  = field%ilevel
            jlevel  = field%jlevel
            !
            field_ => S_omega_tot(iomega,jomega,ilevel,jlevel)
            !
          case (3)
            field => SR_omega_obj(iterm)
            field%gridvalue(:) = field%gridvalue(:)*sc
            !
            iomega  = field%iomega 
            jomega  = field%jomega 
            !
            ilevel  = field%ilevel
            jlevel  = field%jlevel
            !
            field_ => SR_omega_tot(iomega,jomega,ilevel,jlevel)
            !
          case (4)
            field => bob_omega_obj(iterm)
            field%gridvalue(:) = field%gridvalue(:)*b_rot/r(:)**2*sc
            !
            iomega  = field%iomega 
            jomega  = field%jomega 
            !
            ilevel  = field%ilevel
            jlevel  = field%jlevel
            !
            field_ => Bob_omega_tot(iomega,ilevel,jlevel)
          case (5)
            field => p2q_omega_obj(iterm)
            field%gridvalue(:) = field%gridvalue(:)*sc
            !
            iomega  = field%iomega 
            jomega  = field%jomega 
            !
            ilevel  = field%ilevel
            jlevel  = field%jlevel
            !
            field_ => p2q_omega_tot(iomega,jomega,ilevel,jlevel)
          case (6)
            field => q_omega_obj(iterm)
            field%gridvalue(:) = field%gridvalue(:)*sc
            !
            iomega  = field%iomega 
            jomega  = field%jomega 
            !
            ilevel  = field%ilevel
            jlevel  = field%jlevel
            !
            field_ => q_omega_tot(iomega,jomega,ilevel,jlevel)
          case (7)
            !field => brot(1)
            field => brot_omega_obj(iterm)
            field%gridvalue(:) = field%gridvalue(:)*b_rot/r(:)**2*sc
            !
            iomega  = field%iomega 
            jomega  = field%jomega 
            !
            ilevel  = field%ilevel
            jlevel  = field%jlevel
            !
            field_ => brot_omega_tot(iomega,ilevel,jlevel)
            !
          case (8)
            ! A special case of Diab couplings with 1st derivatives wrt r
            field => Dipole_omega_obj(iterm)
            !
            iomega  = field%iomega 
            jomega  = field%jomega 
            !
            ilevel  = field%ilevel
            jlevel  = field%jlevel
            !
            field_ => Dipole_omega_tot(iomega,jomega,ilevel,jlevel)
            !
          case (9)
            ! A special case of NAC couplings with 1st derivatives wrt r
            field  => NAC_omega_obj(iterm)
            !
            iomega  = field%iomega 
            jomega  = field%jomega 
            !
            ilevel  = field%ilevel
            jlevel  = field%jlevel
            !
            field_ => NAC_omega_tot(iomega,ilevel,jlevel)
            !
          case (10)
            ! A special case of Diab couplings with 1st derivatives wrt r
            field => Diab_omega_obj(iterm)
            !
            iomega  = field%iomega 
            jomega  = field%jomega 
            !
            ilevel  = field%ilevel
            jlevel  = field%jlevel
            !
            field_=> Diab_omega_tot(iomega,ilevel,jlevel)
            !
          case default
            stop 'illegal object in LambdaSigma-Omega'
          end select
          !
          ! The coupled Omega basis set: the NACs and the DBOC-like terms are already included in the coupled J=0
          ! vibrational solution and are skipped here; the matrix elements of all other fields are accumulated over
          ! all pairs of channels (ilevel,jlevel) of the two Omega-blocks into the pseudo-channel element (1,1)
          ! of the corresponding *_omega_tot objects.
          !
          if (job%omega_coupled) then
            !
            if (iobject==9.or.iobject==10) cycle
            !
            ! BRot is the transformed unit matrix, i.e. diagonal in the channels (as in the uncoupled case,
            ! where only its diagonal elements are used)
            if (iobject==7.and.field%ilevel/=field%jlevel) cycle
            !
            select case (iobject)
            case (1)
              field_ => L_omega_tot(iomega,jomega,1,1)
            case (2)
              field_ => S_omega_tot(iomega,jomega,1,1)
            case (3)
              field_ => SR_omega_tot(iomega,jomega,1,1)
            case (4)
              field_ => Bob_omega_tot(iomega,1,1)
            case (5)
              field_ => p2q_omega_tot(iomega,jomega,1,1)
            case (6)
              field_ => q_omega_tot(iomega,jomega,1,1)
            case (7)
              field_ => brot_omega_tot(iomega,1,1)
            case (8)
              field_ => Dipole_omega_tot(iomega,jomega,1,1)
            end select
            !
          endif
          !
          ! check if the field wass not allocated at previous call to prevent multiple allocatetions
          !
          !if (.not.fields_allocated) then
          !  allocate(field_%matelem(totalroots,totalroots),stat=alloc)
          !  call ArrayStart(field%name,alloc,size(field%matelem),kind(field%matelem))
          !  field_%matelem = 0
          !endif
          !
          iomega  = field%iomega
          jomega  = field%jomega
          !
          omegai = field%omegai
          omegaj = field%omegaj
          !
          ! find iomega for this omega (with sign)
          iomega_ = 1
          do while (nint(Omega_grid(iomega_)%omega-abs(omegai) )/=0)
            iomega_= iomega_ +1
          enddo
          !
          ! find iomega for this omegaj (with sign)
          jomega_ = 1
          do while (nint(Omega_grid(jomega_)%omega-abs(omegaj) )/=0)
            jomega_= jomega_ +1
          enddo
          !
          ! contracted functions: channel slots (ilevel_c,jlevel_c) and the offsets of the channel components
          ! (ioff,joff) within the multi-channel functions of the coupled Omega basis set
          !
          ilevel_c = ilevel ; jlevel_c = jlevel ; ioff = 0 ; joff = 0
          !
          if (job%omega_coupled) then
            ilevel_c = 1 ; jlevel_c = 1
            ioff = (ilevel-1)*ngrid ; joff = (jlevel-1)*ngrid
          endif
          !
          nroots_i = contracted(iomega_,ilevel_c)%Ndimen
          nroots_j = contracted(jomega_,jlevel_c)%Ndimen
          !
          if (associated(field_%matelem) .eqv. .false.) then
            !
            allocate(field_%matelem(nroots_i,nroots_j),stat=alloc)
            call ArrayStart(field_%name,alloc,size(field_%matelem),kind(field_%matelem))
            !
            field_%matelem = 0
            field_%Nterms = totalroots
            !
          endif
          !
          field_%omegai = omegai
          field_%omegaj = omegaj
          !
          field_%iomega = iomega
          field_%jomega = jomega
          !
          field_%ilevel = ilevel_c
          field_%jlevel = jlevel_c
          !
          ! a special case of a NAC
          !
          if (iobject==9) then
             !
             !$omp parallel do private(i) shared(kinmatcalc) schedule(guided)
             do i = 1,ngrid
               kinmatcalc(i,:) = field%gridvalue(i)*kinmat1(i,:)
             enddo
             !$omp end parallel do
             !
             allocate(nacmat_(nroots_i,ngrid),stat=alloc)
             call ArrayStart('nacmat_',alloc,size(nacmat_),kind(nacmat_))
             !
             allocate(vibmat_(nroots_i,nroots_j),stat=alloc)
             call ArrayStart('vibmat_',alloc,size(vibmat_),kind(vibmat_))
             !
             call dgemm('T','N',nroots_i,ngrid,ngrid,alpha_,contracted(iomega_,ilevel)%vector,ngrid,&
                        kinmatcalc,ngrid,beta_,nacmat_,nroots_i)
             call dgemm('N','N',nroots_i,nroots_j,ngrid,alpha_,nacmat_,nroots_i,&
                        contracted(jomega_,jlevel)%vector,ngrid,beta_,vibmat_,nroots_i)
             !
             field_%matelem =   vibmat_
             !
             deallocate(nacmat_,vibmat_)
             call ArrayStop('nacmat_')
             call ArrayStop('vibmat_')
             !
          else
             !
             do iroot = 1,nroots_i
               !
               !if (iomega_/=icontrvib(i)%iomega) cycle
               !iroot = icontrvib(i)%iroot
               !ilevel_ = icontrvib(i)%ilevel
               !
               !if( ilevel/=ilevel_ ) cycle
               !
               !vect_i(1:Ngrid) = contracted(iomega_)%vector((ilevel-1)*ngrid+1:ilevel*ngrid,i)
               !
               vect_i(1:ngrid) = contracted(iomega_,ilevel_c)%vector(ioff+1:ioff+ngrid,iroot)
               !
               !if (iomega/=iomega_.and.jomega/=iomega_) cycle
               !
               do jroot = 1,nroots_j
                 !
                 !if (jomega_/=icontrvib(j)%iomega) cycle
                 !jroot = icontrvib(j)%iroot
                 !jlevel_ = icontrvib(j)%ilevel
                 !
                 !if (jlevel/=jlevel_) cycle
                 !
                 !vect_j(1:Ngrid) = contracted(jomega_)%vector((jlevel-1)*ngrid+1:jlevel*ngrid,j)
                 !
                 vect_j(1:ngrid) = contracted(jomega_,jlevel_c)%vector(joff+1:joff+ngrid,jroot)
                 !
                 ! in the grid representation of the vibrational basis set
                 ! the matrix elements are evaluated simply by a summation of over the grid points
                 !
                 field_%matelem(iroot,jroot)  = field_%matelem(iroot,jroot) + &
                                                sum(vect_i(:)*(field%gridvalue(:))*vect_j(:))
                 !
                 ! If intensity%threshold%dipole is given and TM is smaller than this threshold set the TM-value to zero
                 ! is applied to the dipole (iobject=Nobjects) and quadrupole (iobject=Nobjects-3) moments
                 !if (iobject==Nobjects-3.or.iobject==Nobjects) then
                 !  if (abs(field%matelem(ilevel,jlevel))<intensity%threshold%dipole) field%matelem(ilevel,jlevel) = 0
                 !endif
                 !
                 !field_%matelem(jroot,iroot) = field_%matelem(iroot,jroot)
                 !
                 ! (for the coupled Omega basis set the threshold is applied to the accumulated values below)
                 if (iobject==8.and..not.job%omega_coupled) then
                   if (abs(field_%matelem(iroot,jroot))<intensity%threshold%dipole) field_%matelem(iroot,jroot) = 0
                 endif
                 !
               enddo
             enddo
          endif
          !
          !
          ! printing out transition moments
          !
          if ( iobject==8.and. iverbose>=4.and.action%intensity.and.intensity%tdm.and..not.job%omega_coupled ) then
            !
            do iroot = 1,nroots_i
              !
              i = contracted(iomega_,ilevel)%ilevel(iroot)
              !
              !if (iomega_/=icontrvib(i)%iomega.or.ilevel/=icontrvib(i)%ilevel) cycle
              !iroot = icontrvib(i)%iroot
              !
              do jroot = 1,nroots_j
                !
                j = contracted(jomega_,jlevel)%ilevel(jroot)
                !
                !if (jomega_/=icontrvib(j)%iomega.or.jlevel/=icontrvib(j)%ilevel) cycle
                !jroot = icontrvib(j)%iroot
                !
                ! dipole selection rules
                !
                if ( abs(field_%matelem(iroot,jroot))>sqrt(small_) ) then
                  !
                  write(out,'("<",i2,2(",",i4),",",f8.1,"|","mu","|",i2,2(",",i4),",",f8.1,"> = ",es18.8)') &
                    icontrvib(i)%istate,&
                    i,icontrvib(i)%v,omegai,&
                    icontrvib(j)%istate,  &
                    j,icontrvib(j)%v,omegaj,&
                    field_%matelem(iroot,jroot)
                  !
                endif
                !
                !endif
                !
              enddo
            enddo
            !
          endif
          !
        enddo
        !
      enddo
      !
      deallocate(vect_i,vect_j)
      call ArrayStop('vect_ij')
      !
      ! The coupled Omega basis set: the dipole threshold and the printout of the vibrational transition moments
      ! are applied to the matrix elements accumulated over all channels
      !
      if (job%omega_coupled.and.NDipole_omega>0) then
        !
        do iomega = 1,Nomegas
          do jomega = 1,Nomegas
            !
            field_ => Dipole_omega_tot(iomega,jomega,1,1)
            !
            if (.not.associated(field_%matelem)) cycle
            !
            where (abs(field_%matelem)<intensity%threshold%dipole) field_%matelem = 0
            !
            if ( iverbose>=4.and.action%intensity.and.intensity%tdm ) then
              !
              iomega_ = 1
              do while (nint(Omega_grid(iomega_)%omega-abs(Omega_grid(iomega)%omega) )/=0)
                iomega_= iomega_ +1
              enddo
              !
              jomega_ = 1
              do while (nint(Omega_grid(jomega_)%omega-abs(Omega_grid(jomega)%omega) )/=0)
                jomega_= jomega_ +1
              enddo
              !
              do iroot = 1,size(field_%matelem,dim=1)
                !
                i = contracted(iomega_,1)%ilevel(iroot)
                !
                do jroot = 1,size(field_%matelem,dim=2)
                  !
                  j = contracted(jomega_,1)%ilevel(jroot)
                  !
                  if ( abs(field_%matelem(iroot,jroot))>sqrt(small_) ) then
                    !
                    write(out,'("<",i2,2(",",i4),",",f8.1,"|","mu","|",i2,2(",",i4),",",f8.1,"> = ",es18.8)') &
                      icontrvib(i)%istate,i,icontrvib(i)%v,Omega_grid(iomega)%omega,&
                      icontrvib(j)%istate,j,icontrvib(j)%v,Omega_grid(jomega)%omega,&
                      field_%matelem(iroot,jroot)
                    !
                  endif
                  !
                enddo
              enddo
              !
            endif
            !
          enddo
        enddo
        !
      endif
      !
      if (allocated(kinmat1)) then
        deallocate(kinmat1,kinmatcalc)
        call ArrayStop('kinmat1')
      endif
      !
      if (allocated(kinmat)) then
        deallocate(kinmat)
        call ArrayStop('kinmat')
      endif
      !
      !vibrational overlap for spin magnetic dipole
      if (action%overlap) then
        !
        if (.not.fields_allocated) then
          allocate(overlap_matelem(totalroots,totalroots),stat=alloc)
          call ArrayStart('overlap',alloc,size(overlap_matelem),kind(overlap_matelem))
        endif
        do ilevel = 1,totalroots
          do jlevel = 1,ilevel
            !
            overlap_matelem(ilevel,jlevel) = sum(contrfunc(:,ilevel)*contrfunc(:,jlevel))
            !
            ! If intensity%threshold%dipole is given and TM is smaller than this threshold set the TM-value to zero
            if (abs(field%matelem(ilevel,jlevel))<intensity%threshold%dipole) field%matelem(ilevel,jlevel) = 0
            !
            overlap_matelem(jlevel,ilevel) = overlap_matelem(ilevel,jlevel)
            !
          enddo
        enddo
      endif
      !
      fields_allocated = .true.
      !
      if (allocated(psipsi_ark)) then
        deallocate(psipsi_ark)
        call ArrayStop('psipsi_ark')
      endif
      !
      if (present(nenerout)) nenerout = 0
      !
      if (present(enerout)) then
        enerout = 0
      endif
      !
    case ("VIB")
      !
      allocate(icontrvib(ngrid*Nestates),stat=alloc)
      allocate(contrfunc(ngrid,ngrid*Nestates),stat=alloc)
      call ArrayStart('contrfunc',alloc,1_ik,kind(contrfunc),size(contrfunc,kind=hik))
      call ArrayStart('icontrvib',alloc,1_ik,ik,int(ngrid*Nestates*(14+6*2),kind=hik))
      !
      allocate(vibmat(ngrid,ngrid),vibener(ngrid),contrenergy(ngrid*Nestates),vec(ngrid),stat=alloc)
      call ArrayStart('vibmat',alloc,size(vibmat),kind(vibmat))
      call ArrayStart('vibener',alloc,size(vibener),kind(vibener))
      call ArrayStart('contrenergy',alloc,size(contrenergy),kind(contrenergy))
      call ArrayStart('vec',alloc,size(vec),kind(vec))
      allocate(kinmat(ngrid,ngrid),stat=alloc)
      call ArrayStart('kinmat',alloc,size(kinmat),kind(kinmat))
      !
      ! only needed if NACs are present
      if (nnac>0.or.nbobvib>0) then
        allocate(kinmat1(ngrid,ngrid),kinmatcalc(ngrid,ngrid),stat=alloc)
        call ArrayStart('kinmat1',alloc,2_ik*size(kinmat1),kind(kinmat1))
      endif
      !
      if (trim(solution_method)=="LOBATTO") then
        allocate(LobAbs(ngrid),LobWeights(ngrid),LobDerivs(ngrid,ngrid),stat=alloc)
        call ArrayStart('LobAbs',alloc,size(LobAbs),kind(LobAbs))
        call ArrayStart('LobWeights',alloc,size(LobWeights),kind(LobWeights))
        call ArrayStart('LobDerivs',alloc,size(LobDerivs),kind(LobDerivs))
      endif
      !
      ! Lobbato grids, abcissas and weighs
      if (grid%nsub == 6) then
        call LobattoAbsWeights(LobAbs,LobWeights,ngrid,grid%rmin,grid%rmax)
        call derLobattoMat(LobDerivs,ngrid-2,LobAbs,LobWeights)
      endif
      !
      if (Nnac>0.or.Nbobvib>0) then
        !
        call kinetic_energy_grid_points(ngrid,kinmat,kinmat1)
        !
      else
        !
        if (trim(solution_method)/="LOBATTO") then 
          !
          call kinetic_energy_grid_points(ngrid,kinmat)
          !
        else
          !
          call kinetic_energy_grid_points(ngrid,kinmat,LobWeights=LobWeights,LobDerivs=LobDerivs)
          !
        endif
        !
      endif
      !
      if (iverbose>=4) call MemoryReport
      !
      do istate = 1,Nestates
        !
        !vibmat = 0
        !
        if (iverbose>=6) write(out,'("istate = ",i0)') istate
        !
        ! reconstruct quanta for the bra-state
        !
        imulti = poten(istate)%multi
        ilambda = poten(istate)%lambda
        spini = poten(istate)%spini
        !
        if (iverbose>=4) call TimerStart('Build vibrational Hamiltonian')
        !
        vibmat = kinmat
        !
        !$omp parallel do private(igrid,f_rot,epot,f_l2,iL2,erot) shared(vibmat) schedule(guided)
        do igrid =1, ngrid
          !
          if (iverbose>=6) write(out,'("igrid = ",i0)') igrid
          !
          ! the centrifugal factor will be needed for the L**2 term
          !
          f_rot=b_rot/r(igrid)**2*sc
          !
          !
          ! the diagonal term with the potential function
          !
          epot = poten(istate)%gridvalue(igrid)*sc
          !
          !
          ! Another diagonal term:
          ! The L^2 term (diagonal): (1) L2(R) is used if provided otherwise
          ! an approximate value Lambda*(Lamda+1) is assumed.
          !
          f_l2 = 0 ! real(ilambda*(ilambda+1),rk)*f_rot
          do iL2 = 1,Nl2
            if (L2(iL2)%istate==istate.and.L2(iL2)%jstate==istate) then
              f_l2 = f_rot*L2(iL2)%gridvalue(igrid)
              exit
            endif
          enddo
          !
          erot = f_l2
          !
          ! the diagonal matrix element will include PEC +L**2 as well as the vibrational kinetic contributions.
          vibmat(igrid,igrid) = vibmat(igrid,igrid) + epot + erot
          !
        enddo
        !$omp end parallel do
        !
        if (iverbose>=4) call TimerStop('Build vibrational Hamiltonian')
        !
        select case (trim(poten(istate)%integration_method))
          !
        case ('NUMEROV')
          !
          ! we need only these many roots
          !
          nroots = min(job%vibmax(istate),Ngrid)
          allocate(mu_rr(1:ngrid),stat=alloc)
          call ArrayStart('mu_rr',alloc,size(mu_rr),kind(mu_rr))
          !
          mu_rr = 2.0_rk*b_rot
          !
          !write(out,"('Error: ME_numerov is not implemented yet')")
          !stop 'Error: ME_numerov is not implemented yet'
          !
          !nroots = min(nroots,ngrid-2),job%vibmax(istate)
          !
          nroots = job%vibmax(istate)
          !
          job%vibenermax(istate) = min(maxval(poten(istate)%gridvalue),job%vibenermax(istate))
          !
          call ME_numerov(nroots,(/grid%rmin,grid%rmax/),ngrid-1,ngrid-1,r,poten(istate)%gridvalue,mu_rr,1,0,&
                          job%vibenermax(istate),iverbose,vibener(1:nroots+1),vibmat)
          deallocate(mu_rr)
          call ArrayStop('mu_rr')
          !
          vibener = vibener*sc
          !
          ! or as many as below job%upper_ener if required by the input
          if ((job%vibenermax(istate))*sc<safe_max) then
            nroots = maxloc(vibener(:)-vibener(1),dim=1,mask=vibener(:).le.job%vibenermax(istate)*sc)
          endif
          !
          if (istate==1) zpe = vibener(1)
          !
        case ('NONE','RAW')
          !
          write(out,"(a)") 'NONE,RAW are beeing deactivated'
          !
          stop 'NONE,RAW are beeing deactivated'
          !
          vibener = poten(istate)%gridvalue*sc
          !
          nroots = Ngrid
          !
          vibmat = 0
          do i=1,nroots
            vibmat(i,i) = 1.0_ark !/sqrt(hstep)
          enddo
          !
          if (istate==1) zpe = minval(vibener(:))
          !
        case default
          !
          if (job%vibmax(istate)>ngrid/2) then
            !
            call lapack_syev(vibmat,vibener)
            !
            ! we need only these many roots
            Nroots = min(ngrid,job%vibmax(istate))
            !
            ! or as many as below job%upper_ener if required by the input
            if ((job%vibenermax(istate))*sc<safe_max) then
              nroots = maxloc(vibener(:)-vibener(1),dim=1,mask=vibener(:).le.job%vibenermax(istate)*sc)
            endif
            !
          else
            !
            ! some diagonalizers needs the following parameters to be defined
            !
            ! diagonalize the vibrational hamiltonian using the DSYEVR routine from LAPACK
            ! DSYEVR computes selected eigenvalues and, optionally, eigenvectors of a real n by n symmetric matrix A.
            ! The matrix is first reduced to tridiagonal form, using orthogonal similarity transformations.
            ! Then whenever possible, DSYEVR computes the eigenspectrum using Multiple Relatively Robust Representations (MR).
            !
            jobz = 'V'
            vrange(1) = -0.0_rk ; vrange(2) = (job%vibenermax(istate))*sc
            if (.not.job%zShiftPECsToZero) vrange(1) = -safe_max
            irange(1) = 1 ; irange(2) = min(job%vibmax(istate),Ngrid)
            nroots = Ngrid
            rng = 'A'
            !
            if (job%vibmax(istate)/=1e8) then
              rng = 'I'
            elseif (job%vibenermax(istate)<1e8) then
              rng = 'V'
            endif
            !
            call lapack_syevr(vibmat,vibener,rng=rng,jobz=jobz,iroots=nroots,vrange=real(vrange,kind=8),irange=irange)
            !
            !call lapack_syev(vibmat,vibener)
            !
          endif
          !
          ! ZPE is obatined only from the lowest state
          !
          if (istate==1) zpe = vibener(1)
          !
        end select
        !
        if (nroots<1) then
          nroots = 1
          vibener = 0
          vibmat = 0
          vibmat(1,1) = 1.0_rk
        endif
        !
        ! write the pure vibrational energies and the corresponding eigenfunctions into global matrices
        contrfunc(:,totalroots+1:totalroots+nroots) = vibmat(:,1:nroots)
        contrenergy(totalroots+1:totalroots+nroots) = vibener(1:nroots)
        !
        !vibmat_rk = vibmat
        !
        !call schmidt_orthogonalization(ngrid,nroots,vibmat_rk)
        !
        !contrfunc_rk(:,totalroots+1:totalroots+nroots) = vibmat_rk(:,1:nroots)
        !
        ! assign the eigenstates with quanta
        do i=1,nroots
          icontrvib(totalroots + i)%istate =  istate
          icontrvib(totalroots + i)%v = i-1
        enddo
        !
        ! increment the global counter of the vibrational states
        !
        totalroots = totalroots + nroots
        !
      enddo
      !
      ! sorting basis states (energies, basis functions and quantum numbers) from different
      ! states all together according with their energies
      !
      do ilevel = 1,totalroots
        !
        energy_ = contrenergy(ilevel)
        !
        ! skip sorting for DVR-raw representaions
        if (icontrvib(ilevel)%istate>Nrefstates) cycle
        !
        do jlevel=ilevel+1,totalroots
          !
          if (icontrvib(jlevel)%istate>Nrefstates) cycle
          !
          if ( energy_>contrenergy(jlevel) ) then
            !
            ! energy
            !
            energy_=contrenergy(jlevel)
            contrenergy(jlevel) = contrenergy(ilevel)
            contrenergy(ilevel) = energy_
            !
            ! basis function
            !
            vec(:) = contrfunc(:,jlevel)
            contrfunc(:,jlevel) = contrfunc(:,ilevel)
            contrfunc(:,ilevel) = vec(:)
            !
            ! qunatum numbers
            !
            istate = icontrvib(jlevel)%istate
            icontrvib(jlevel)%istate = icontrvib(ilevel)%istate
            icontrvib(ilevel)%istate = istate
            !
            i = icontrvib(jlevel)%v
            icontrvib(jlevel)%v = icontrvib(ilevel)%v
            icontrvib(ilevel)%v = i
            !
          endif
          !
        enddo
        !
      enddo
      !
      ! print out the vibrational fields in the J=0 representaion
      if (iverbose>=4) then
        write(out,'(/"Vibrational (contracted) energies: ")')
        write(out,'("    i        Energy/cm    State v"/)')
        do i = 1,totalroots
          istate = icontrvib(i)%istate
          write(out,'(i5,f18.6," [ ",2i4," ] ",a)') i,(contrenergy(i)-contrenergy(1))/sc,istate,icontrvib(i)%v, &
            trim(poten(istate)%name)
        enddo
      endif
      !
      if (job%print_vibrational_energies_to_file ) then
        open(unit=u1, file='J0_vibrational_energies.dat',status='replace',action='write')
        write(u1,'(/"Vibrational (contracted) energies: ")')
        write(u1,'("    i        Energy/cm    State v"/)')
        do i = 1,totalroots
          istate = icontrvib(i)%istate
          write(u1,'(i5,f18.6," [ ",2i4," ] ",a)') i,(contrenergy(i))/sc,istate,icontrvib(i)%v, &
            trim(poten(istate)%name)
        enddo
        close(u1)
      endif
      !
      !
      ! check the orthogonality of the basis
      !
      if (iverbose>=3) then
        !
        if (iverbose>=6) write(out,'(/"Check the contracted basis for ortho-normality")')
        !
        if (action%intensity.and.intensity%overlap) then
          !
          write(out,'(/"Vibrational overlap integrals: ")')
          ! write(out,'("    State-i    <i|j>   State-j"/)')
          write(out,"(1x,a7,1x,a7,6x,a10)") 'State-i','State-j', '<i|j>'
          !
        endif
        !
        !omp parallel do private(ilevel,jlevel,psipsi_t) schedule(guided)
        do ilevel = 1,totalroots
          do jlevel = 1,ilevel
            !
            !
            psipsi_t  = sum(contrfunc(:,ilevel)*contrfunc(:,jlevel))
            !
            if (iverbose>=6) then
              if (icontrvib(ilevel)%istate/=icontrvib(jlevel)%istate.and.ilevel/=jlevel.and.abs(psipsi_t)>sqrt(small_)) then
                write(out,"('orthogonality is brocken : <',i4,'|',i4,'> (',f16.6,')')") ilevel,jlevel,psipsi_t
                stop 'Brocken orthogonality'
              endif
              !
              if (ilevel==jlevel.and.abs(psipsi_t-1.0_rk)>sqrt(small_)) then
                write(out,"('normalization is brocken:  <',i4,'|',i4,'> (',f16.6,')')") ilevel,jlevel,psipsi_t
                stop 'Brocken normalization'
              endif
            endif
            !
            ! Reporting the quality of the matrix elemenst
            !
            if (action%intensity.and.intensity%overlap.and.&
                icontrvib(ilevel)%istate/=icontrvib(jlevel)%istate) then
              !
              write(out,'("<",i2,",",i4,"|",i2,",",i4,"> = ",es18.8)') icontrvib(ilevel)%istate,    &
                icontrvib(ilevel)%v,            &
                icontrvib(jlevel)%istate,       &
                icontrvib(jlevel)%v,            &
                psipsi_t
            endif
            !
            if (iverbose>=6) then
              if (ilevel/=jlevel) then
                write(out,"('<',i4,'|',i4,'> = ',e16.2,'<-',8x,'0.0')") ilevel,jlevel,psipsi_t
              else
                write(out,"('<',i4,'|',i4,'> = ',f16.2,'<-',8x,'1.0')") ilevel,jlevel,psipsi_t
              endif
            endif
            !
          enddo
        enddo
        !omp end parallel do
        !
      endif
      !
      !deallocate(vibmat_rk)
      !call ArrayStop('vibmat_rk')
      !
      !allocate(matelem_rk(totalroots,totalroots),stat=alloc)
      !call ArrayStart('matelem_rk',alloc,size(matelem_rk),kind(matelem_rk))
      !
      deallocate(kinmat)
      call ArrayStop('kinmat')
      !
      deallocate(vec)
      call ArrayStop('vec')
      !
      ! save contrfunc(:, :)
      vibrational_totalroots = totalroots
      !
      ! keep vibrational basis functions for other applicaitons
      !if (trim(job%basis_set)=='KEEP') then
      !  !
      !  if (.not.allocated(vibrational_contrfunc)) then
      !    !
      !    allocate(vibrational_quantum_number(ngrid*Nestates),stat=alloc)
      !    allocate(vibrational_contrfunc(ngrid,ngrid*Nestates),stat=alloc)
      !    call ArrayStart('vibrational_contrfunc',alloc,size(vibrational_contrfunc),kind(vibrational_contrfunc))
      !    call ArrayStart('vibrational_quantum_number',alloc,ngrid*Nestates*(14+6*2),ik)
      !    !
      !  endif
      !  !
      !  vibrational_contrfunc = contrfunc(:, 1:totalroots)
      !  vibrational_quantum_number = icontrvib(1:totalroots)
      !  !
      !endif
      !
      if (iverbose>=4) call TimerStop('Solve vibrational part')
      !
      if (iverbose>=4) call TimerStart('Compute vibrational matrix elements')
      !
      ! Now we need to compute all vibrational matrix elements of all field of the Hamiltonian, except for the potentials V,
      ! which together with the vibrational kinetic energy operator are diagonal on the contracted basis developed
      !
      ! allocate arrays for matrix elements for all hamiltonian fields
      !
      ! introducing a new field for the centrifugal matrix
      !
      if (.not.fields_allocated) then
        !
        allocate(brot(1),stat=alloc)
        allocate(brot(1)%matelem(totalroots,totalroots),stat=alloc)
        call ArrayStart('brot',alloc,size(brot(1)%matelem),kind(brot(1)%matelem))
        !
      endif
      !
      do iobject = 1,Nobjects
        !
        if (iobject==Nobjects-2) cycle
        !
        Nmax = fieldmap(iobject)%Nfields
        !
        if (Nmax==0) cycle 
        !
        if ( action%intensity .and.((iobject==Nobjects  .and.intensity%tdm ).or.&
                                   ( iobject==Nobjects-3.and.intensity%tqm ).or.&
                                   ( iobject==Nobjects-4.and.intensity%tdm ).or.&
                                   ( iobject==Nobjects-5.and.intensity%tdm ) ) ) then
          !
          write(out,'(/"Vibrational transition moments: ")')
          ! write(out,'("    State    TM   State"/)')
          write(out,"(A8,A20,25X,A8,A19)") 'State', 'TM', 'State', 'Value'
          !
        endif
        !
        ! each field type constits of Nmax terms
        !
        do iterm = 1,Nmax
          !
          select case (iobject)
            !
          case (1)
            field => poten(iterm)
          case (2)
            field => spinorbit(iterm)
          case (3)
            field => l2(iterm)
          case (4)
            field => lxly(iterm)
            field%gridvalue(:) = field%gridvalue(:)*b_rot/r(:)**2*sc
            !
            !if (.not.job%legacy_version) then 
            !  do ibobrot = 1,Nbobrot
            !    if (bobrot(ibobrot)%istate==field%istate.and.bobrot(ibobrot)%jstate==field%jstate.and.istate==jstate) then
            !      field%gridvalue(:) = field%gridvalue(:) + bobrot(ibobrot)%gridvalue(:)*b_rot/r(:)**2*sc
            !      exit
            !    endif
            !  enddo
            !endif
            !
          case (5)
            field => spinspin(iterm)
          case (6)
            field => spinspino(iterm)
          case (7)
            field => bobrot(iterm)
            field%gridvalue(:) = field%gridvalue(:)*b_rot/r(:)**2*sc
          case (8)
            field => spinrot(iterm)
          case (9)
            field => diabatic(iterm)
          case (10)
            field => lambdaopq(iterm)
          case (11)
            field => lambdap2q(iterm)
          case (12)
            field => lambdaq(iterm)
          case (13)
            ! A special case of NAC couplings with 1st derivatives wrt r
            field => nac(iterm)
          case (14)
            field => bobvib(iterm)
          case (15)
            field => lambdam(iterm)
          case (16)
            field => lambdan(iterm)
          case (17)
            field => spinorbit_eta(iterm)
          case (18)
            field => spinspin_theta(iterm)
          case (Nobjects-5)
            field => magnetrot(iterm)
          case (Nobjects-4)
            field => magnetictm(iterm)
          case (Nobjects-3)
            field => quadrupoletm(iterm)
          case (Nobjects-2)
            field => abinitio(iterm)
          case (Nobjects-1)
            field => brot(iterm)
            field%name = 'BROT'
            if (.not.fields_allocated) then
              allocate(field%gridvalue(ngrid),stat=alloc)
              call ArrayStart(field%name,alloc,size(field%gridvalue),kind(field%gridvalue))
            endif
            field%gridvalue(:) = b_rot/r(:)**2*sc
          case (Nobjects)
            !if (.not.action%intensity) cycle
            field => dipoletm(iterm)
          end select
          !
          ! check if the field wass not allocated at previous call to prevent multiple allocations
          !
          if (.not.fields_allocated) then
            allocate(field%matelem(totalroots,totalroots),stat=alloc)
            call ArrayStart(field%name,alloc,size(field%matelem),kind(field%matelem))
          endif
          !
          field%matelem = 0
          !
          select case (iobject)
          case (1)
            ! poten%matelem is not used in Hamiltonian construction (contrenergy is used on diagonal)
            continue
          case default
            !
            !$omp parallel do private(ilevel,jlevel) schedule(guided)
            do ilevel = 1,totalroots
              do jlevel = 1,ilevel
                !
                ! Fast state-pair filter: only integrate vibrational matrix elements for electronic
                ! state pairs coupled by this field (exact, skips unused off-block state pairs).
                if (.not.action%overlap) then
                  if (iobject==Nobjects-1) then
                    if (Nl2==0 .and. icontrvib(ilevel)%istate/=icontrvib(jlevel)%istate) cycle
                  else
                    if (.not.( (icontrvib(ilevel)%istate==field%istate.and.icontrvib(jlevel)%istate==field%jstate) .or. &
                               (icontrvib(ilevel)%istate==field%jstate.and.icontrvib(jlevel)%istate==field%istate) )) cycle
                  endif
                endif
                !
                ! in the grid representation of the vibrational basis set
                ! the matrix elements are evaluated simply by a summation of over the grid points
                !
                !psipsi_ark = real(contrfunc(:,ilevel)*(field%gridvalue(:))*contrfunc(:,jlevel),kind=ark)
                !
                !f_ark = simpsonintegral_ark(ngrid-1,psipsi_ark)
                !
                !field%matelem(ilevel,jlevel) = f_ark
                !
                !psipsi(:) = contrfunc(:,ilevel)*(field%gridvalue(:))
                !
                !field%matelem(ilevel,jlevel)  = ddot(ngrid,psipsi,1,contrfunc(:,jlevel),1)
                !
                !psipsi_t  = sum(contrfunc(:,ilevel)*contrfunc(:,jlevel))
                !
                field%matelem(ilevel,jlevel)  = sum(contrfunc(:,ilevel)*(field%gridvalue(:))*contrfunc(:,jlevel))
                !
                ! A special case of the non-diagonal integration of NAC
                !
                ! If intensity%threshold%dipole is given and TM is smaller than this threshold set the TM-value to zero
                ! is applied to the dipole (iobject=Nobjects) and quadrupole (iobject=Nobjects-3) moments
                !
                if (iobject==Nobjects-5.or.iobject==Nobjects-4.or.iobject==Nobjects-3.or.iobject==Nobjects) then
                  if (abs(field%matelem(ilevel,jlevel))<intensity%threshold%dipole) field%matelem(ilevel,jlevel) = 0
                endif
                !
                field%matelem(jlevel,ilevel) = field%matelem(ilevel,jlevel)
                !
                !matelem_rk(ilevel,jlevel)  = sum(contrfunc_rk(:,ilevel)*real(field%gridvalue(:),rk)*contrfunc_rk(:,jlevel))
                !
                !matelem_rk(ilevel,jlevel)  = sum(contrfunc_rk(:,ilevel)*( (grid_rk(:)-2.24_rk )*0.6_rk )* &
                !                                                                        contrfunc_rk(:,jlevel))
                !
                !psipsi_rk = contrfunc_rk(:,ilevel)*real(field%gridvalue(:),rk)*contrfunc_rk(:,jlevel)
                !
                !psipsi_rk = contrfunc_rk(:,ilevel)*( (grid_rk(:)-2.24_rk )*0.6_rk )*contrfunc_rk(:,jlevel)
                !
                !f_rk = simpsonintegral_rk(ngrid-1,psipsi_rk)
                !
                !matelem_rk(ilevel,jlevel) = f_rk
                !
                !matelem_rk(jlevel,ilevel) = matelem_rk(ilevel,jlevel)
                !
                !
              enddo
            enddo
            !$omp end parallel do
            !
          case (13)
            !
            ! A special case of a NAC
            !
            if (iverbose>=4) call TimerStart('Compute nacmat_ nac')
            !
            allocate(nacmat_(totalroots,ngrid),stat=alloc)
            call ArrayStart('nacmat_',alloc,size(nacmat_),kind(nacmat_))
            !
            !$omp parallel do private(i) shared(kinmatcalc) schedule(guided)
            do i = 1,ngrid
              kinmatcalc(i,:) = field%gridvalue(i)*kinmat1(i,:)
            enddo
            !$omp end parallel do
            !
            call dgemm('T','N',totalroots,ngrid,ngrid,alpha_,contrfunc,ngrid,&
                       kinmatcalc,ngrid,beta_,nacmat_,totalroots)
            call dgemm('N','N',totalroots,totalroots,ngrid,alpha_,nacmat_,totalroots,&
                       contrfunc,ngrid,beta_,field%matelem,totalroots)
            !
            deallocate(nacmat_)
            call ArrayStop('nacmat_')
            !
            if (iverbose>=4) call TimerStop('Compute nacmat_ nac')
            !
          case (14)
            !
            ! Kinetic energy term BOBvib
            !
            if (iverbose>=4) call TimerStart('Compute BobVib')
            !
            allocate(bobvibmat_(totalroots,ngrid),stat=alloc)
            call ArrayStart('bobvibmat_',alloc,size(bobvibmat_),kind(bobvibmat_))
            !
            allocate(kinmatcalc_(ngrid,ngrid),stat=alloc)
            call ArrayStart('kinmatcalc_',alloc,size(kinmatcalc_),kind(kinmatcalc_))
            !
            !$omp parallel do private(i) shared(kinmatcalc_) schedule(guided)
            do i = 1,ngrid
              kinmatcalc_(:,i) = kinmat1(:,i)*field%gridvalue(i)
            enddo
            !$omp end parallel do
            !
            ! minus here is becasue we changed the direction of the momentum operator 
            call dgemm('N','N',ngrid,ngrid,ngrid,alpha_minus,kinmatcalc_,ngrid,&
                       kinmat1,ngrid,beta_,kinmatcalc,ngrid)
            !
            !omp parallel do private(i,j) shared(kinmatcalc) schedule(guided)
            !do i = 1,ngrid
            !  do j = i,ngrid
            !    ! minus here is becasue we changed the direction of the momentum operator 
            !    kinmatcalc(i,j) = -sum(kinmat1(i,:)*field%gridvalue(:)*kinmat1(:,j))
            !    kinmatcalc(j,i) = kinmatcalc(i,j)
            !  enddo
            !enddo
            !omp end parallel do
            !
            call dgemm('T','N',totalroots,ngrid,ngrid,alpha_,contrfunc,ngrid,&
                       kinmatcalc,ngrid,beta_,bobvibmat_,totalroots)
            call dgemm('N','N',totalroots,totalroots,ngrid,alpha_,bobvibmat_,totalroots,&
                       contrfunc,ngrid,beta_,field%matelem,totalroots)
            !
            deallocate(bobvibmat_)
            call ArrayStop('bobvibmat_')
            !
            deallocate(kinmatcalc_)
            call ArrayStop('kinmatcalc_')
            !
            if (iverbose>=4) call TimerStop('Compute BobVib')
            !
          end select
          !
          ! printing out transition moments
          !
          if ( action%intensity .and.((iobject==Nobjects  .and.intensity%tdm ).or.&
                                     ( iobject==Nobjects-3.and.intensity%tqm ).or.&
                                     ( iobject==Nobjects-4.and.intensity%tdm ).or.&
                                     ( iobject==Nobjects-5.and.intensity%tdm ) ) ) then
            !
            do ilevel = 1,totalroots
              do jlevel = 1,totalroots
                !
                istate = icontrvib(ilevel)%istate
                jstate = icontrvib(jlevel)%istate
                !
                if ( iverbose>=4.and.abs(field%matelem(ilevel,jlevel))>(small_).and.istate==field%istate.and.&
                !if ( iverbose>=4 .and. istate==field%istate.and.&   ! remove the check on magnitude --- print all
                    jstate==field%jstate ) then
                  !                        NB:   hard limit 40 characters to field name, may lead to truncation!!!
                  write(out,'("<",i2,",",i4,"|",a40,5x,"|",i2,",",i4,"> = ",2es18.8)') icontrvib(ilevel)%istate, &
                    icontrvib(ilevel)%v,       &
                    trim(field%name),          &
                    icontrvib(jlevel)%istate,  &
                    icontrvib(jlevel)%v,       &
                    field%matelem(ilevel,jlevel)  ! &
                  !,matelem_rk(ilevel,jlevel)
                  !
                endif
                !
                !endif
                !
              enddo
            enddo
            !
          endif
          !
        enddo
        !
      enddo
      !
      if (action%overlap) then
        !
        if (.not.fields_allocated) then
          allocate(overlap_matelem(totalroots,totalroots),stat=alloc)
          call ArrayStart('overlap',alloc,size(overlap_matelem),kind(overlap_matelem))
        endif
        do ilevel = 1,totalroots
          do jlevel = 1,ilevel
            !
            overlap_matelem(ilevel,jlevel) = sum(contrfunc(:,ilevel)*contrfunc(:,jlevel))
            !
            ! If intensity%threshold%dipole is given and TM is smaller than this threshold set the TM-value to zero
            if (abs(field%matelem(ilevel,jlevel))<intensity%threshold%dipole) field%matelem(ilevel,jlevel) = 0
            !
            overlap_matelem(jlevel,ilevel) = overlap_matelem(ilevel,jlevel)
            !
          enddo
        enddo
      endif
      !
      fields_allocated = .true.
      !
      !deallocate(contrfunc_rk)
      !call ArrayStop('contrfunc_rk')
      !
      !deallocate(matelem_rk)
      !call ArrayStop('matelem_rk')
      !
      if (allocated(kinmat1)) then
        deallocate(kinmat1,kinmatcalc)
        call ArrayStop('kinmat1')
      endif
      !
      if (allocated(psipsi_ark)) then
        deallocate(psipsi_ark)
        call ArrayStop('psipsi_ark')
      endif
      !
      ! dealocate some objects
      !
      deallocate(vibmat,vibener)
      call ArrayStop('vibmat')
      call ArrayStop('vibener')
      !
      !deallocate(grid_rk)
      !call ArrayStop('grid_rk')
      !
      ! checkpoint the matrix elements of dipoles if required
      !
      if (trim(job%IO_dipole)=='SAVE') then
           call check_point_dipoles('SAVE',iverbose,totalroots)
      endif
      !
      if (iverbose>=4) call TimerStop('Compute vibrational matrix elements')
      !
    end select
    !
    ! First we start a loop over J - the total angular momentum quantum number
    !
    if (action%save_eigen_J) then
      !
      allocate(eigen(nJ,sym%NrepresCs),basis(nJ),stat=alloc)
      if (alloc/=0) stop 'problem allocating eigen'
      !
      ! initialize the following fields
      do irot = 1,nJ
        do irrep = 1,sym%NrepresCs
          eigen(irot,irrep)%Nlevels = 0
          eigen(irot,irrep)%Ndimen = 0
        enddo
      enddo
      !
    endif
    !
    ! save contrfunc(:, :)
    vibrational_totalroots = totalroots
    !
    ! keep vibrational basis functions for other applicaitons
    if (trim(job%basis_set)=='KEEP') then
      !
      if (.not.allocated(vibrational_contrfunc)) then
        !
        allocate(vibrational_quantum_number(totalroots),stat=alloc)
        allocate(vibrational_contrfunc(ngrid*vibrational_Nchannels,totalroots),stat=alloc)
        call ArrayStart('vibrational_contrfunc',alloc,size(vibrational_contrfunc),kind(vibrational_contrfunc))
        call ArrayStart('vibrational_quantum_number',alloc,totalroots*(14+6*2),ik)
        !
      endif
      !
      vibrational_contrfunc(:, 1:totalroots) = contrfunc(:, 1:totalroots)
      vibrational_quantum_number(1:totalroots) = icontrvib(1:totalroots)
      !
    endif
    !
    if (job%IO_eigen=='SAVE') then
      !
      filename =  trim(job%eigenfile%vectors)//'_vectors.chk'
      write(ioname, '(a, i4)') 'Eigenvectors file '
      call IOstart(trim(ioname),iunit)
      !
      if (job%IO_eigen_ascii) then
         open(iunit,form='formatted',action='write',status='replace',file=filename) 
         write(iunit,"('J range:',2f8.1)") jmin,jmax
      else
         open(unit = iunit, form='unformatted', action = 'write',status='replace' , file = filename)
         write(iunit) 'eigenvectors-chk/start'
         write(iunit) nJ,jmin,jmax
      endif
      !
      filename =  trim(job%eigenfile%vectors)//'_vib.chk'
      write(ioname, '(a, i4)') 'Contracted vib basis set on the grid'
      call IOstart(trim(ioname),vibunit)
      open(unit = vibunit, action = 'write',status='replace' , file = filename)
      !
      write(vibunit,'("totalroots   = ",i8)') totalroots
      !
      ! For the coupled Omega basis set (CONTRACTION OMEGA COUPLED) each contracted function has Nchannels components
      ! (channels of its Omega-block in the Omega representation, zero for the missing channels), written one after
      ! another, i.e. Npoints*Nchannels values per function
      !
      if (vibrational_Nchannels>1) then
        write(vibunit,'(" Npoints   = ",i8,"   Nchannels = ",i4)') grid%npoints,vibrational_Nchannels
      else
        write(vibunit,'(" Npoints   = ",i8)') grid%npoints
      endif
      !
      do i = 1,totalroots
        istate = icontrvib(i)%istate
        write(vibunit,'(i5,f18.6,3x,2i4,3x,a)') i,(contrenergy(i)-contrenergy(1))/sc,icontrvib(i)%istate,icontrvib(i)%v, &
          trim(poten(istate)%name)
        do k = 1,grid%npoints*vibrational_Nchannels
          write(vibunit,'(e20.12)') contrfunc(k,i)
        enddo
        !
      enddo
      !
      write(vibunit,"('End of contracted basis')")
      !
      if (trim(solution_method)=="LOBATTO") then
        write(vibunit,"('Start of Lobatto Weights - needed for internal testing in RmatReact code')")
        do k=1, grid%npoints
          write(vibunit,'(e20.12)') LobWeights(k)
        enddo
        write(vibunit,"('End of Lobatto Weights')")
      endif
      !
      close(unit = vibunit, status='keep')
      !
    endif
    !
    if (job%IO_density=='SAVE') then
      !
      ! Reduced vibrational (bond-length) density
      !
      filename =  trim(job%eigenfile%vectors)//'_dens.chk'
      write(ioname, '(a, i4)') 'Reduced density file '
      call IOstart(trim(ioname),vibunit)
      open(unit = vibunit, action = 'write',status='replace' , file = filename)
      !
      write(vibunit,"('Start of Densities')")
      !
    endif
    !
    if (trim(solution_method)=="LOBATTO") then
      deallocate(LobDerivs,LobAbs,LobWeights)
      call ArrayStop('LobDerivs')
      call ArrayStop('LobAbs')
      call ArrayStop('LobWeights')
    endif
    !
    if (allocated(contrfunc)) then
      deallocate(contrfunc)
      call ArrayStop('contrfunc')
    endif
    !
    if (present(nenerout)) nenerout = 0
    !
    if (present(enerout)) then
      enerout = 0
    endif
    !
    loop_jval : do irot = 1,nJ
      !
      jval = J_list(irot)
      !
      if (jval<jmin) cycle
      !
      if (iverbose>=4) write(out,'(/"j = ",f9.1/)') jval
      !
      ! define the bookkeeping of the quantum numbers for the sigma-lambda basis set
      !
      select case(trim(job%contraction))
        !
      case("OMEGA")
        !
        ! define the bookkeeping of the quantum numbers for the sigma-lambda basis set
        !
        if (iverbose>=3) write(out,'("Define the quanta book-keeping")')
        !
        ! Now we combine together the vibrational-Omega basis functions  and |J,Omega> (as product)
        ! and the corresponding quantum numbers to form our final contracted basis set as well as
        ! the numbering of the contratced basis functions using only one index i.
        !
        ! first count the contracted states of the product basis set
        !
        isym = 0
        i = 0
        Nsym(:) = 0
        do ivib =1, totalroots
          !
          omega = icontrvib(ivib)%omega
          !
          ! link the states in Omega-vibrarional and |J,Omega> basis functions
          !
          if (abs(omega)>jval) cycle
          !
          ! size of the symmetrised basis: 
          isym = isym + 1
          !
          ! non-symmetrised basis count
          i = i + 1
          !
          ! double increment to account for the degenerate contribution if omega/=0
          if (int(2.0*omega)/=0) i  = i + 1
          !
          if ( nint(2.0_rk*omega)==0) then
             !
             ! the parity of an Omega=0 function is (-1)^J p, where p is the sigma_v parity of its (label) channel
             ! (iparity = 0 for p=+1 and 1 for p=-1, see Transform_Sigma_Lambda_to_Omega_representation);
             ! J is always integer if omega==0; ipar = 1 is A' and ipar=2 is A"
             ipar = mod( nint(jval)+Omega_grid(icontrvib(ivib)%iomega)%qn(ilabel_omega(ivib))%iparity,2 )+1
             !
             Nsym(ipar) = Nsym(ipar) + 1
             !
           else
             !
             do ipar = 1,2
                !
                Nsym(ipar) = Nsym(ipar) + 1
                !
             enddo
             !
          endif
          !
        enddo
        !
        ! this how many states we get in total after the product of the
        ! vibrational and sigma-lambda basis sets:
        Ntotal = i
        !
        if (Ntotal==0) then
          write(out,'("The size of the rovibronic basis set is zero. Check the CONTRACTION parameters.")')
          stop "The size of the rovibronic basis set is zero"
        endif
        !
        ! allocate the book keeping array to manage the mapping between
        ! the running index i and the vibrational ivib and lamda-sigma ilevel quantum numbers
        allocate(icontr(Ntotal),stat=alloc)
        !
        ! Hamiltonian in irreps 
        allocate(transform(1)%matrix(max(1,Nsym(1)),max(1,Nsym(1))),stat=alloc)
        allocate(transform(2)%matrix(max(1,Nsym(2)),max(1,Nsym(2))),stat=alloc)
        !
        call ArrayStart('transform',alloc,size(transform(1)%matrix),kind(transform(1)%matrix))
        call ArrayStart('transform',alloc,size(transform(2)%matrix),kind(transform(2)%matrix))
        !
        allocate(transform(1)%irec( max( 1,Nsym(1) ) ),stat=alloc)
        allocate(transform(2)%irec( max( 1,Nsym(2) ) ),stat=alloc)
        !
        call ArrayStart('transform',alloc,size(transform(1)%irec),kind(transform(1)%irec))
        call ArrayStart('transform',alloc,size(transform(2)%irec),kind(transform(2)%irec))
        !
        ! Unitary transformations to the irreps from Omega-representation
        allocate(transform(1)%U(max(1,Nsym(1)),Ntotal),stat=alloc)
        allocate(transform(2)%U(max(1,Nsym(2)),Ntotal),stat=alloc)
        !
        call ArrayStart('transform',alloc,size(transform(1)%matrix),kind(transform(1)%matrix))
        call ArrayStart('transform',alloc,size(transform(2)%matrix),kind(transform(2)%matrix))
        !
        allocate(HmatxU(Ntotal,max(Nsym(1),Nsym(2))),stat=alloc)
        call ArrayStart('HmatxU',alloc,size(HmatxU),kind(HmatxU))
        !
        allocate(Hsym_(max(Nsym(1),Nsym(2)),max(Nsym(1),Nsym(2))),stat=alloc)
        call ArrayStart('Hsym_',alloc,size(Hsym_),kind(Hsym_))
        !
        allocate(ilevel2i(Ntotal,2),stat=alloc)
        call ArrayStart('ilevel2i',alloc,size(ilevel2i),kind(ilevel2i))
        !
        if (iverbose>=4) write(out,'(/"Contracted basis set:")')
        if (iverbose>=4) write(out,'("     i     jrot iroot ivib ilevel v     spin    sigma lambda   omega   Name")')
        !
        ! build the bookkeeping: the object icontr will store this information
        !
        i = 0
        Nsym(:) = 0
        !
        transform(1)%U = 0 
        transform(2)%U = 0 
        !
        do iroot = 1,totalroots
          !
          omega = icontrvib(iroot)%omega
          !
          if (abs(omega)>jval) cycle
          !
          ilevel =  icontrvib(iroot)%ilevel
          iomega = icontrvib(iroot)%iomega
          ivib = icontrvib(iroot)%ivib
          tau_lambdai = 0 ; if (omega<0) tau_lambdai = 1
          !
          ! the quantum numbers (labels) are taken from the label channel: for the uncoupled basis set this is ilevel,
          ! for the coupled basis set it is the dominant channel of the multi-channel function (ilevel = 1 is then a
          ! pseudo-channel used to address the matrix elements)
          !
          ilabel      =  ilabel_omega(iroot)
          !
          istate      =  Omega_grid(iomega)%qn(ilabel)%istate
          sigma       =  Omega_grid(iomega)%qn(ilabel)%sigma
          ilambda     =  Omega_grid(iomega)%qn(ilabel)%ilambda
          spini       =  Omega_grid(iomega)%qn(ilabel)%spin
          !
          do ipar = 1,2
             !
             if (nint(2.0_rk*omega)==0.and.ipar==2) cycle
             !
             i = i + 1
             !
             icontr(i) = omega_grid(iomega)%qn(ilabel)
             icontr(i)%ivib = ivib
             icontr(i)%iroot = iroot
             icontr(i)%ilevel = ilevel
             icontr(i)%v = icontrvib(iroot)%v
             !
             icontr(i)%omega = omega*(-1.0_rk)**ipar
             !
             icontr(i)%iomega = iomega
             !
             ! find iomega for this omega (with sign)
             iomega = 1
             do while (nint(abs(Omega_grid(iomega)%omega-icontr(i)%omega ))/=0)
               iomega= iomega +1
             enddo
             !
             icontr(i)%iomega = iomega
             !
             !icontrvib(i)%iomega = iomega
             !
             icontr(i)%spin = Omega_grid(iomega)%qn(ilabel)%spin
             !
             ! print the quantum numbers
             if (iverbose>=4) then
               write(out,'(i6,1x,f8.1,1x,i4,1x,i4,1x,i4,1x,i4,1x,f8.1,1x,f8.1,1x,i4,1x,f8.1,3x,a)') &
                 i,jval,iroot,ivib,ilevel,&
                 icontr(i)%v,spini,sigma,ilambda,icontr(i)%omega,trim(poten(istate)%name)
             endif
             !
          enddo
          !
          if ( nint(2.0_rk*omega)==0) then
             !
             ! the parity of an Omega=0 function is (-1)^J p, where p is the sigma_v parity of its (label) channel
             ! (iparity = 0 for p=+1 and 1 for p=-1); J is always integer if omega==0; ipar = 1 is A' and ipar=2 is A"
             ipar = mod( nint(jval)+Omega_grid(icontrvib(iroot)%iomega)%qn(ilabel_omega(iroot))%iparity,2 )+1
             !
             Nsym(ipar) = Nsym(ipar) + 1
             !
             isym = Nsym(ipar) 
             !
             ! symmetry unitary transformation matrix elements:
             !
             transform(ipar)%U(isym,i) = 1.0_ark
             !
             transform(ipar)%irec(isym) = i
             !
             ilevel2i(i,ipar) = i
             !
           else
             !
             do ipar = 1,2
                !
                Nsym(ipar) = Nsym(ipar) + 1
                !
                isym = Nsym(ipar) 
                !
                ! here jval - omega is always integer and parity=0,1, i.e. ipar-1.
                ! The channel i of the -Omega block is the sigma_v image of the channel i of the +Omega block,
                ! U(-Omega)_{n',i} = (-1)^(e_n) U(+Omega)_{n,i} (see Transform_Sigma_Lambda_to_Omega_representation),
                ! i.e. sigma_v |J,Omega,i> = (-1)^(J-Omega) |J,-Omega,i>, consistent with the Lambda-Sigma (vib) parity
                ! (previously (-1)^int(J) was used, which is wrong when (-1)^(e_n-Omega+int(Omega)) differs between
                ! the states, e.g. for 2Sigma-, 3Pi or 4Pi states)
                !
                ipower = ipar-1+mod(nint(Jval-abs(omega)),2)
                !
                ! symmetry unitary transformation matrix elements. 
                ! Here i should correspond to omega, while i-1 is for -omega
                !
                !if (mod(int(Jval),2)==0) then 
                  !
                  transform(ipar)%U(isym,i)   = 1.0_ark/sqrt(2.0_ark)
                  transform(ipar)%U(isym,i-1) = 1.0_ark/sqrt(2.0_ark)*(-1.0_rk)**ipower
                  !
                !else
                !  transform(ipar)%U(isym,i-1)   = 1.0_ark/sqrt(2.0_ark)
                !  transform(ipar)%U(isym,i)     = 1.0_ark/sqrt(2.0_ark)*(-1.0_rk)**ipower
                !endif
                !
                ! store the primitive record in the irrep 
                transform(ipar)%irec(isym) = i
                !
                ilevel2i(i,ipar) = i-2+ipar
                !
             enddo
             !
          endif
          !
        enddo
        !
        ! check unitariy of the Us:
        !
        do isym = 1,2
          do jsym=isym,2
            !
            Hsym_(1:Nsym(isym),1:Nsym(jsym)) = matmul( transform(isym)%U(1:Nsym(isym),:),transpose(transform(jsym)%U(1:Nsym(jsym),:)) )
            !
            do i1 = 1,Nsym(isym)
               do i2 =1,Nsym(jsym)
                  !
                  check_symmetry = .false.
                  if (isym==jsym.and.i1==i2) then 
                     check_symmetry = (abs(Hsym_(i1,i2)-1.0_rk)>sqrt(small_))
                  else
                     check_symmetry = (abs(Hsym_(i1,i2))>sqrt(small_))
                  endif
                  ! 
                  if (check_symmetry) then
                     write(out,"('Error-Omega: wrong unitary elements of UxU^+',4i5,f18.8)") isym,jsym,i1,i2,Hsym_(i1,i2)
                     !
                     write(out,"('  Omegas = ',2f5.1)") icontr(i1)%omega,icontr(i2)%omega
                     write(out,"('  v = ',2i5)") icontr(i1)%v,icontr(i2)%v
                     write(out,"('  ivib = ',2i5)") icontr(i1)%ivib,icontr(i2)%ivib
                     write(out,"('  level = ',2i5)") icontr(i1)%ilevel,icontr(i2)%ilevel
                     !
                     stop 'Error-Omega: wrong unitary elements of UxU^+'
                     !
                  endif
               enddo
            enddo
            !
          enddo
        enddo
        !
        ! allocate the hamiltonian matrix and an array for the energies of this size Ntotal
        allocate(hmat(Ntotal,Ntotal),stat=alloc)
        call ArrayStart('hmat',alloc,size(hmat),kind(hmat))
        !
        if (iverbose>=4) call MemoryReport
        !
        call Compute_rovibronic_Hamiltonian_in_omega_vib_representation(iverbose,jval,ngrid,Ntotal,Nomega_states,&
                                                                        sc,icontr,contrenergy,hmat)
        !
        ! Transformation to the symmetrized basis set
        !
        ! |v,J,Omega,tau> = 1/sqrt(2) [ |v,J,Omega>+(-1)^(J-Omega+tau) |v,J,-Omega> ]
        !
        HmatxU(1:Ntotal,1:Nsym(1)) = matmul( hmat,transpose(transform(1)%U) )
        transform(1)%matrix(1:Nsym(1),1:Nsym(1)) = matmul( transform(1)%U,HmatxU(1:Ntotal,1:Nsym(1)) )
        !
        HmatxU(1:Ntotal,1:Nsym(2)) = matmul( hmat,transpose(transform(2)%U) )
        transform(2)%matrix(1:Nsym(2),1:Nsym(2)) = matmul( transform(2)%U,HmatxU(1:Ntotal,1:Nsym(2)) )
        !
        ! check non-diagnal (between symmetries) matrix elements:
        Hsym_(1:Nsym(1),1:Nsym(2)) = matmul( transform(1)%U,HmatxU(1:Ntotal,1:Nsym(2)) )
        !
        do i1 = 1,Nsym(1)
           do i2 =1,Nsym(2) 
              if (abs(Hsym_(i1,i2))>100.0*sqrt(small_)) then
                 write(out,"('Error-Omega: non-zero elements between symmetries 1 & 2 ',2i5,f18.8)") i1,i2,Hsym_(i1,i2)
                 !
                 write(out,"('  Omegas = ',2f5.1)") icontr(i1)%omega,icontr(i2)%omega
                 write(out,"('  v = ',2i5)") icontr(i1)%v,icontr(i2)%v
                 write(out,"('  ivib = ',2i5)") icontr(i1)%ivib,icontr(i2)%ivib
                 write(out,"('  level = ',2i5)") icontr(i1)%ilevel,icontr(i2)%ilevel
                 !
                 !stop 'Error-Omega: non-zero elements between symmetries'
              endif
           enddo
        enddo
        !
        allocate(vec(Ntotal),stat=alloc)
        call ArrayStart('vec',alloc,size(vec),kind(vec))
        !
      case('VIB')
        !
        if (iverbose>=3) write(out,'("Define the quanta book-keeping")')
        !
        call define_quanta_bookkeeping(iverbose,jval,Nestates,Nlambdasigmas)
        !
        if (Nlambdasigmas==0) cycle loop_jval
        !
        if (iverbose>=3) write(out,'("...done!")')
        !
        ! Now we combine together the vibrational and sigma-lambda basis functions (as product)
        ! and the corresponding quantum numbers to form our final contracted basis set as well as
        ! the numbering of the contratced basis functions using only one index i.
        !
        ! first count the contracted states of the product basis set
        !
        i = 0
        do ilevel = 1,Nlambdasigmas
          do ivib =1, totalroots
            !
            if (quanta(ilevel)%istate/=icontrvib(ivib)%istate) cycle
            i = i + 1
          enddo
        enddo
        !
        ! this how many states we get in total after the product of the
        ! vibrational and sigma-lambda basis sets:
        Ntotal = i
        !
        if (Ntotal==0) then
          write(out,'("The size of the rovibronic basis set is zero. Check the CONTRACTION parameters.")')
          stop "The size of the rovibronic basis set is zero"
        endif
        !
        ! allocate the book keeping array to manage the mapping between
        ! the running index i and the vibrational ivib and lamda-sigma ilevel quantum numbers
        allocate(icontr(Ntotal),stat=alloc)
        !
        allocate(ilambdasigmas_v_icontr(totalroots,Nlambdasigmas),stat=alloc)
        call ArrayStart('ilambdasigmas_v_icontr',alloc,size(ilambdasigmas_v_icontr),kind(ilambdasigmas_v_icontr))
        !
        ilambdasigmas_v_icontr = 0
        !
        if (iverbose>=4) write(out,'(/"Contracted basis set:")')
        if (iverbose>=4) write(out,'("     i     jrot ilevel ivib state v     spin    sigma lambda   omega   Name")')
        !
        ! build the bookkeeping: the object icontr will store this informtion
        !
        i = 0
        do ilevel = 1,Nlambdasigmas
          !
          istate = quanta(ilevel)%istate
          sigma = quanta(ilevel)%sigma
          imulti = quanta(ilevel)%imulti
          ilambda = quanta(ilevel)%ilambda
          omega = quanta(ilevel)%omega
          spini = quanta(ilevel)%spin
          tau_lambdai = 0 ; if (ilambda<0) tau_lambdai = 1
          !
          do ivib =1,totalroots
            !
            ! link the states in vibrarional and spin-rot basis components for the VIB contraction
            !
            if (quanta(ilevel)%istate/=icontrvib(ivib)%istate) cycle
            !
            i = i + 1
            !
            icontr(i) = quanta(ilevel)
            icontr(i)%ivib = ivib
            icontr(i)%ilevel = ilevel
            icontr(i)%v = icontrvib(ivib)%v
            icontr(i)%istate = istate
            !
            icontr(i)%sigma = sigma
            icontr(i)%imulti = imulti
            icontr(i)%ilambda = ilambda
            icontr(i)%omega = omega
            icontr(i)%spin = spini
            ! iomega is introduced for consistance with the omega representation where it is important 
            icontr(i)%iomega = int(omega) 
            if (mod(nint(2.0_rk*omega+1.0_rk),2)==0 ) icontr(i)%iomega = nint((2.0_rk*omega-1.0_rk)*0.5_rk)
            !
            ilambdasigmas_v_icontr(ivib,ilevel) = i
            !
            ! print the quantum numbers
            if (iverbose>=4) then
              write(out,'(i6,1x,f8.1,1x,i4,1x,i4,1x,i4,1x,i4,1x,f8.1,1x,f8.1,1x,i4,1x,f8.1,3x,a)') &
                i,jval,ilevel,ivib,istate,&
                icontr(i)%v,spini,sigma,ilambda,omega,trim(poten(istate)%name)
            endif
            !
          enddo
        enddo
        !
        ! Store the basis set quantum numbers as part of the eigenfunciton checkpoint 
        if (job%IO_eigen=='SAVE') then
          !
          if (job%IO_eigen_ascii) then
            !
            write(iunit,"(a)") 'basis set quantum numbers/start'
            write(iunit,"(a)") 'State      v    ilambda  spin  Sigma Omega'
            !
            do k = 1,Ntotal
              !
              write(iunit,'(i8,1x,i7,1x,i2,1x,3f8.1,3i4)') icontr(k)%istate,icontr(k)%v,icontr(k)%ilambda,&
                           icontr(k)%spin,icontr(k)%sigma,icontr(k)%omega !,icontr(k)%iomega,icontr(k)%ivib,icontr(k)%ilevel
            enddo
            !
            write(iunit,"(a)") 'basis set quantum nummbers/end'
            !
          else
            !
            write(iunit) Ntotal
            !
            do k = 1,Ntotal
              !
              write(iunit) icontr(k)%istate,icontr(k)%v,icontr(k)%ilambda,&
                           icontr(k)%spin,icontr(k)%sigma,icontr(k)%omega,icontr(k)%iomega,icontr(k)%ivib,icontr(k)%ilevel
            enddo
            !
            write(iunit) 'contr-basis/end'
            !
          endif
          !
        endif
        !
        ! allocate the hamiltonian matrix and an array for the energies of this size Ntotal
        allocate(hmat(Ntotal,Ntotal),stat=alloc)
        call ArrayStart('hmat',alloc,size(hmat),kind(hmat))
        !
        !call Compute_rovibronic_Hamiltonian_in_lambda_sigma_representation(iverbose,jval,ngrid,Ntotal,Nlambdasigmas,&
        !                                                                   sc,icontr,contrenergy,Nspin_max,multi_max,threej,hmat)

        call Compute_rovibron_Hamiltonian_lambda_S_repres_opt(iverbose,jval,ngrid,Ntotal,Nlambdasigmas,&
                                                                           sc,icontr,contrenergy,Nspin_max,multi_max,threej,hmat)

        !
        ! Transformation to the symmetrized basis set
        !
        ! |v,Lambda,Sigma,J,Omega,tau> = 1/sqrt(2) [ |v,Lambda,Sigma,J,Omega>+(-1)^tau |v,-Lambda,-Sigma,J,-Omega> ]
        !
        allocate(iswap(Ntotal),vec(Ntotal),Nirr(Ntotal,2),tau(Ntotal),ilevel2isym(Ntotal,2),stat=alloc)
        call ArrayStart('iswap-vec',alloc,size(iswap),kind(iswap))
        call ArrayStart('vec',alloc,size(vec),kind(vec))
        call ArrayStart('Nirr',alloc,size(Nirr),kind(Nirr))
        allocate(ilevel2i(Ntotal,2),stat=alloc)
        call ArrayStart('ilevel2i',alloc,size(ilevel2i),kind(ilevel2i))
        !
        iswap = 0
        Nsym = 0
        Nlevels = 0
        ilevel2i = 0
        ilevel2isym = 0
        Nirr = 0
        !
        !omp parallel do private(istate,sigmai,ilambda,spini,omegai,ibib,j,jstate,sigmaj,jlambda,omegaj,spinj,jvib) &
        !                        shared(iswap,vec) schedule(guided)
        do i = 1,Ntotal
          !
          istate = icontr(i)%istate
          sigmai = icontr(i)%sigma
          ilambda = icontr(i)%ilambda
          spini = icontr(i)%spin
          omegai = real(ilambda,rk)+sigmai
          ivib    = icontr(i)%v
          !
          if (iswap(i)/=0) cycle
          !
          if (ilambda==0.and.nint(sigmai)==0) then
            !
            Nlevels = Nlevels + 1

            itau = nint(spini+Jval)
            if (poten(istate)%parity%pm==-1) itau = itau+1
            !
            itau = abs(itau)
            !
            tau(Nlevels) = (-1.0_rk)**itau
            !
            if (mod(itau,2)==1) then
              Nsym(2) = Nsym(2) + 1
              ilevel2isym(Nlevels,2) = nsym(2)
              ilevel2i(Nlevels,2) = i
              Nirr(Nlevels,2) = 1
            else
              Nsym(1) = Nsym(1) + 1
              ilevel2isym(Nlevels,1) = nsym(1)
              ilevel2i(Nlevels,1) = i
              Nirr(Nlevels,1) = 1
            endif
            !
            iswap(i) = i
            !ilevel2i(Nlevels,1) = i
            !
          else
            !
            do  j = 1,Ntotal
              !
              jstate  = icontr(j)%istate
              sigmaj  = icontr(j)%sigma
              jlambda = icontr(j)%ilambda
              omegaj  = real(jlambda,rk)+sigmaj
              spinj   = icontr(j)%spin
              jvib    = icontr(j)%v
              !
              if (ilambda==-jlambda.and.nint(2.0*sigmai)==-nint(2.0*sigmaj).and. &
                  istate==jstate.and.ivib==jvib.and.nint(2.0*spini)==nint(2.0*spinj)) then
                !
                Nsym(:) = Nsym(:) + 1
                Nlevels = Nlevels + 1
                Nirr(Nlevels,:) = 1
                !
                if (ilambda>jlambda.or.sigmaj<sigmai) then
                  !
                  ilevel2i(Nlevels,1) = i
                  ilevel2i(Nlevels,2) = j
                  !
                else
                  !
                  ilevel2i(Nlevels,1) = j
                  ilevel2i(Nlevels,2) = i
                  !
                endif
                !
                ilevel2isym(Nlevels,1:2) = nsym(1:2)
                !
                itau = -ilambda+nint(spini-sigmai)+nint(Jval-omegai)
                !
                if (ilambda==0.and.poten(istate)%parity%pm==-1) itau = itau+1
                !
                tau(Nlevels) = (-1.0_rk)**itau
                !
                iswap(i) = j*(-1)**itau
                iswap(j) = i*(-1)**itau
                !
                exit
                !
              endif
              !
            enddo
            !
          endif
          !
        enddo
        !omp end parallel do
        !
        ! Nlevels is the number of states disregarding the degeneracy
        ! Nroots is the total number of roots including the degenerate states
        !
        allocate(transform(1)%matrix(max(1,Nsym(1)),max(1,Nsym(1))),stat=alloc)
        allocate(transform(2)%matrix(max(1,Nsym(2)),max(1,Nsym(2))),stat=alloc)
        allocate(transform(1)%irec( max( 1,Nsym(1) ) ),stat=alloc)
        allocate(transform(2)%irec( max( 1,Nsym(2) ) ),stat=alloc)
        !
        call ArrayStart('transform',alloc,size(transform(1)%matrix),kind(transform(1)%matrix))
        call ArrayStart('transform',alloc,size(transform(2)%matrix),kind(transform(2)%matrix))
        call ArrayStart('transform',alloc,size(transform(1)%irec),kind(transform(1)%irec))
        call ArrayStart('transform',alloc,size(transform(2)%irec),kind(transform(2)%irec))
        !
        allocate(Utransform(Nlevels,2,2),stat=alloc)
        call ArrayStart('Utransform',alloc,size(Utransform),kind(Utransform))
        !
        ! Building the transformation to the symmetrized representaion
        !
        do ilevel = 1,Nlevels
          !
          veci = 0
          !
          if (any(Nirr(ilevel,:)==0)) then
            !
            do irrep = 1,sym%NrepresCs
              do itau = 1,Nirr(ilevel,irrep)
                !
                i = ilevel2i(ilevel,irrep)
                istate = icontr(i)%istate
                veci(irrep,irrep) = 1.0_rk
                isym = ilevel2isym(ilevel,irrep)
                transform(irrep)%irec(isym) = ilevel
                !
              enddo
            enddo
            !
          else
            !
            veci(1,1) = sqrt(0.5_rk)
            veci(2,1) = sqrt(0.5_rk)*tau(ilevel)
            veci(1,2) = sqrt(0.5_rk)
            veci(2,2) =-sqrt(0.5_rk)*tau(ilevel)
            !
            do irrep = 1,sym%NrepresCs
              isym = ilevel2isym(ilevel,irrep)
              transform(irrep)%irec(isym) = ilevel
            enddo
            !
          endif
          !
          Utransform(ilevel,:,:) = veci(:,:)
          !
          do jlevel = 1,Nlevels
            !
            vecj = 0
            !
            if (any(Nirr(jlevel,:)==0)) then
              !
              do jrrep = 1,sym%NrepresCs
                do jtau = 1,Nirr(jlevel,jrrep)
                  vecj(jrrep,jrrep) = 1.0_rk
                enddo
              enddo
              !
            else
              !
              vecj(1,1) = sqrt(0.5_rk)
              vecj(2,1) = sqrt(0.5_rk)*tau(jlevel)
              vecj(1,2) = sqrt(0.5_rk)
              vecj(2,2) =-sqrt(0.5_rk)*tau(jlevel)
              !
            endif
            !
            pmat = 0
            !
            do isym = 1,2
              do itau = 1,Nirr(ilevel,isym)
                i = ilevel2i(ilevel,isym)
                do jsym = 1,2
                  do jtau = 1,Nirr(jlevel,jsym)
                    j = ilevel2i(jlevel,jsym)
                    !
                    if (i<=j) then
                      pmat(isym,jsym) = hmat(i,j)
                    else
                      pmat(isym,jsym) = hmat(j,i)
                    endif
                    !
                  enddo
                enddo
              enddo
            enddo
            !
            smat = matmul(transpose(veci),matmul(pmat,vecj))
            !
            !smat = matmul((veci),matmul(pmat,transpose(vecj)))
            !
            do irrep = 1,sym%NrepresCs
              do itau = 1,Nirr(ilevel,irrep)
                !i = ilevel2i(ilevel,isym)
                !
                isym = ilevel2isym(ilevel,irrep)
                !
                do jrrep = 1,sym%NrepresCs
                  do jtau = 1,Nirr(jlevel,jrrep)
                    !j = ilevel2i(jlevel,jsym)
                    jsym = ilevel2isym(jlevel,jrrep)
                    !
                    if (irrep==jrrep) then
                      !
                      transform(irrep)%matrix(isym,jsym) = smat(irrep,irrep)
                      !
                    else
                      !
                      if (abs(smat(irrep,jrrep))>sqrt(small_)) then
                        !
                        i = ilevel2i(ilevel,itau)
                        j = ilevel2i(jlevel,jtau)
                        !
                        istate = icontr(i)%istate
                        sigmai = icontr(i)%sigma
                        ilambda = icontr(i)%ilambda
                        spini = icontr(i)%spin
                        omegai  = icontr(i)%omega
                        ivib    = icontr(i)%v
                        !
                        jstate  = icontr(j)%istate
                        sigmaj  = icontr(j)%sigma
                        jlambda = icontr(j)%ilambda
                        omegaj  = icontr(j)%omega
                        spinj   = icontr(j)%spin
                        jvib    = icontr(j)%v
                        !
                        write(out,'(/"Problem with symmetry: The non-diagonal matrix element is not zero:")')
                        write(out,'(/"i,j = ",2i8," irrep,jrrep = ",2i8," isym,jsym = ",2i8," ilevel,jlevel = ", &
                                   & 2i3," , matelem =  ",g16.9," with zero = ",g16.9)') &
                                   i,j,irrep,jrrep,isym,jsym,ilevel,jlevel,smat(itau,jtau),sqrt(small_)
                        write(out,'(/"<State   v  lambda spin   sigma  omega |H(sym)| State   v  lambda spin' //&
                              '   sigma  omega>")')
                        write(out,'("<",i3,2x,2i4,3f8.1," |H(sym)| ",i3,2x,2i4,3f8.1,"> /= 0")') &
                          istate,ivib,ilambda,spini,sigmai,omegai,jstate,jvib,jlambda,spinj,sigmaj,omegaj
                        write(out,'("<",a10,"|H(sym)|",a10,"> /= 0")') trim(poten(istate)%name),trim(poten(jstate)%name)
                        !
                        stop 'Problem with symmetry: The non-diagonal matrix element is not zero'
                        !
                      endif
                      !
                    endif
                    !
                  enddo
                enddo
              enddo
            enddo

          enddo
          !
        enddo
        !
      case default
        !
        write (out,"('error: illegal contraction',a)") trim(job%contraction)
        stop 'error - illegal CONTRACTION'
        !
      end select
      !
      if (intensity%bound_filter) then
        !
        ! finding unboud states
        ! small interval at the edge of the box
        !
        i = grid%npoints
        !
        do while(i>1)
          !
          i = i - 1
          !
          if (grid%rmax-grid%r(i)>intensity%threshold%deltaR_dens) exit
          !
        enddo
        !
        npoints_last = grid%npoints-i
        !
        !npoints_last = int(intensity%threshold%deltaR_dens/hstep)
        !
        npoints_last = max(10,grid%npoints/50,npoints_last)
        !
        ! get the actual value of the integration range
        !
        intensity%threshold%deltaR_dens = grid%rmax-grid%r(i)
        !
        if (npoints_last>=grid%npoints) then
          write(out,"('wavefunciton unboud check error: too few grid points = ',i7,' use at least 50')") grid%npoints
          stop 'wavefunciton unboud check error: too few grid points'
        endif
        !
        if (iverbose>=3) then
          write(out,'(/"Finding unbound state:")')
          write(out,'("  Density and rmax thresholds:")')
          do istate=1,size(intensity%threshold%bound_density)
            write(out,'("     ",e12.5)') intensity%threshold%bound_density(istate)
            if (intensity%use_bound_rmax) then
               write(out,'("     ",e12.5)') intensity%threshold%bound_rmax(istate)
            endif
          enddo
          write(out,'("  The integration box = ",f15.8,"-",f15.8," Ang")') &
          grid%r(grid%npoints-npoints_last+1),grid%rmax
          !
          write(out,'("  Number of ingegration points = ",i8)') npoints_last
          write(out,'("  Delta R = ",f9.2," grid size = ",f13.6)') intensity%threshold%deltaR_dens,hstep
        endif
        !
      endif
      !
      ! Now we diagonalize the two matrices contructed one by one
      !
      if (iverbose>=2) write(out,'(/"Eigenvalues for J = ",f8.1)') jval
      !
      ! the loop over the two parities
      do irrep = 1,sym%NrepresCs
        !
        nener_total = 0
        !
        Nsym_ = Nsym(irrep)
        !
        ! Some parities can absent for example 1Sigma+ it is only e not f 
        !
        if (Nsym_<1) cycle
        !
        if (iverbose>=3) write(out,'(/"       J      i        Energy/cm  State   v  lambda spin   sigma   omega  parity")')
        !
        if (iverbose>=4) call TimerStart('Diagonalization')
        !
        ! Prepare the Hamiltonian matrix in the symmetrized representaion
        !
        allocate(eigenval(Nsym_),hsym(Nsym_,Nsym_),stat=alloc)
        call ArrayStart('eigenval',alloc,size(eigenval),kind(eigenval))
        call ArrayStart('hsym',alloc,size(hsym),kind(eigenval))
        !
        hsym = transform(irrep)%matrix
        !
        ! Diagonalization of the hamiltonian matrix
        !
        if (iverbose>=6) write(out,'(/"Diagonalization of the hamiltonian matrix")')
        !
        select case (trim(job%diagonalizer))
          !
        case('SYEV')
          !
          call lapack_syev(hsym,eigenval)
          !
          ! we need only these many roots
          Nroots = min(job%nroots(1),Nsym_)
          !
          ! or as many as below job%upper_ener if required by the input
          if (job%upper_ener<1e8) then
            nroots = maxloc(eigenval(:)-eigenval(1),dim=1,mask=eigenval(:).le.job%upper_ener*sc)
          endif
          !
        case('SYEVR')
          !
          ! some diagonalizers needs the following parameters to be defined
          !
          zpe = job%ZPE
          !
          jobz = 'V'
          vrange(1) = -0.0_rk ; vrange(2) = (job%upper_ener+zpe)*sc
          !
          if (.not.job%zShiftPECsToZero) vrange(1) = -safe_max
          !
          irange(1) = 1 ; irange(2) = min(job%nroots(1),Ntotal)
          nroots = job%nroots(1)
          !
          rng = 'A'
          !
          if (irange(2)==Nsym_) then
            rng = 'A'
          elseif (irange(2)<Nsym_) then
            rng = 'I'
          elseif (job%upper_ener<1e15.and.job%upper_ener>small_) then
            rng = 'V'
          endif
          !
          call lapack_syevr(hsym,eigenval,rng=rng,jobz=jobz,iroots=nroots,vrange=real(vrange,kind=8),irange=irange)
          !
          !
        case default
          !
          print "('Unrecognized diagonalizer ',a)", trim(job%diagonalizer)
          stop  'Unrecognized diagonalizer'
          !
        end select
        !
        if (iverbose>=6) write(out,'("...done!")')
        !
        if (iverbose>=4) call TimerStop('Diagonalization')
        !
        ! The ZPE value can be obtained only for the first J in the J_list tau=1.
        ! Otherwise the value from input must be used.
        if (irot==1.and.job%shift_to_zpe.and.iverbose/=0) then
          !
          if (irrep==1) then
            job%ZPE = eigenval(1)/sc
          endif
          !
          if (action%intensity) intensity%ZPE = job%ZPE
          !
        endif
        !
        eigenval(:) = eigenval(:)/sc
        !
        if (iverbose>=4) call TimerStart('Assignment')
        !
        ! Assign the eigevalues with quantum numbers and print them out
        !
        allocate(QNs(Nroots),stat=alloc)
        call ArrayStart('QNs',alloc,size(QNs),kind(QNs))
        !
        allocate(vib_count(Nroots),stat=alloc)
        call ArrayStart('vib_count',alloc,size(vib_count),kind(vib_count))
        vib_count = 0
        !
        !omp parallel do private(i,mterm,f_t,plusminus) shared(maxTerm) schedule(dynamic)
        do i=1,Nroots
          !
          ! to get the assignement we find the term with the largest contribution
          !
          imaxcontr = maxloc(hsym(:,i)**2,dim=1,mask=hsym(:,i)**2.ge.small_)
          !
          ! check if this contribution has already been used and take the second largest coefficient in this case
          !
          maxcontr = hsym(imaxcontr,i)**2
          !
          i0 = 0
          !
          loop_check : do
            !
            loop_ilevel : do ilevel = 1,i-1
              !
              if (imaxcontr==QNs(ilevel)) then
                !
                j = maxloc(hsym(:,i)**2,dim=1,mask=hsym(:,i)**2.ge.small_.and.hsym(:,i)**2.lt.maxcontr)
                imaxcontr = j
                maxcontr = hsym(imaxcontr,i)**2
                i0 = i0 + 1
                !
                if (i0>10) then
                  imaxcontr = maxloc(hsym(:,i)**2,dim=1,mask=hsym(:,i)**2.ge.small_)
                  exit loop_check
                endif
                !
                cycle loop_check
                !
              endif
              !
            enddo loop_ilevel
            exit loop_check
          enddo loop_check
          !
          QNs(i) = imaxcontr
          !
          mlevel = transform(irrep)%irec(imaxcontr)
          mterm = ilevel2i(mlevel,irrep)
          !
          istate = icontr(mterm)%istate
          sigma = icontr(mterm)%sigma
          imulti = icontr(mterm)%imulti
          ilambda = icontr(mterm)%ilambda
          omega = icontr(mterm)%omega
          spini = icontr(mterm)%spin
          v = 0
          !
          ! assign vibrational QN v based on the increasing energy for the same State-Sigma-Lambda
          if (job%assign_v_by_count) then
            !
            loop_ilevel2 : do ilevel = i-1,1,-1
              !
              imaxcontr_ = QNs(ilevel)
              mlevel = transform(irrep)%irec(imaxcontr_)
              mterm_ = ilevel2i(mlevel,irrep)
              istate_ = icontr(mterm_)%istate
              sigmaj = icontr(mterm_)%sigma
              ilambda_ = icontr(mterm_)%ilambda
              !
              if (istate==istate_.and.ilambda==ilambda_.and.nint(sigmaj-sigma)==0) then
                v = vib_count(ilevel)+1
                vib_count(i) = v
                exit loop_ilevel2
              endif
              !
            enddo loop_ilevel2
            !
          else
            !
            ! this is the standard assignment case when the vibrational QN is defined using the largest contribution
            !
            v = icontr(mterm)%v
            vib_count(i) = v
            !
          endif
          !
          if (iverbose>=3) write(out,'(2x,f8.1,i5,f18.6,1x,i3,2x,2i4,3f8.1,3x,a1,4x,"||",a)') &
            jval,i,eigenval(i)-job%ZPE,istate,v,ilambda,spini,sigma,omega,plusminus(irrep), &
            trim(poten(istate)%name)

          if (job%print_rovibronic_energies_to_file ) then
            !  open(unit=u2, file='rovibronic_energies.dat',status='replace',action='write')
            write(u2,'(2x,f8.1,i5,f20.12,1x,i3,2x,2i4,3f8.1,3x,a1,4x,"||",a)') &
              jval,i,eigenval(i)-job%ZPE,istate,v,ilambda,spini,sigma,omega,plusminus(irrep), &
              trim(poten(istate)%name)
            !  close(u2)
          endif
          !
          ! do not count degenerate solutions
          !
          if (i>1.and.abs( eigenval(i)-eigenval(max(i-1,1)) )<job%degen_threshold) cycle
          !
          nener_total = nener_total + 1
          !
          ! for fitting we will need the energies and quantum numbers as a result of this subroutine
          !
          if (present(enerout)) then
            if (nener_total<=size(enerout,dim=3)) then
              enerout(irot,irrep,nener_total) = eigenval(i)
            endif
          endif
          !
          if (present(quantaout)) then
            if (nener_total<=size(enerout,dim=3)) then
              !
              quantaout(irot,irrep,nener_total)%Jrot = Jval
              quantaout(irot,irrep,nener_total)%irot = irot
              quantaout(irot,irrep,nener_total)%istate = istate
              quantaout(irot,irrep,nener_total)%iTAG = poten(istate)%iTAG
              quantaout(irot,irrep,nener_total)%sigma = sigma
              quantaout(irot,irrep,nener_total)%imulti = imulti
              quantaout(irot,irrep,nener_total)%ilambda = ilambda
              quantaout(irot,irrep,nener_total)%omega = omega
              quantaout(irot,irrep,nener_total)%spin  = spini
              quantaout(irot,irrep,nener_total)%v = v
              quantaout(irot,irrep,nener_total)%iparity = irrep-1
              !
            endif
          endif
        enddo
        !
        if (iverbose>=4) call TimerStop('Assignment')
        !
        if (action%save_eigen_J.or.job%IO_eigen=='SAVE'.or.job%IO_density=='SAVE') then
          !
          ! total number of levels for given J,gamma selected for the intensity calculations
          total_roots = 0
          !
          if (iverbose>=4) call TimerStart('Prepare_eigenfuncs_for_intens')
          !
          do i=1,Nroots
            !
            !call Energy_filter(Jval,eigenval(i),irrep,passed)
            !
            if (job%isym_do(irrep)) total_roots = total_roots + 1
            !
          enddo
          !
          total_roots = max(total_roots,1)
          !
          if (action%save_eigen_J) then
            !
            allocate(eigen(irot,irrep)%vect(Ntotal,total_roots),eigen(irot,irrep)%val(total_roots), &
                     eigen(irot,irrep)%quanta(total_roots),stat=alloc)
            call ArrayStart('eigens',alloc,size(eigen(irot,irrep)%vect),kind(eigen(irot,irrep)%vect))
            call ArrayStart('eigens',alloc,size(eigen(irot,irrep)%val),kind(eigen(irot,irrep)%val))
            !
            allocate(basis(irot)%icontr(Ntotal),stat=alloc)
            !
            do i=1,Ntotal
              !
              basis(irot)%icontr(i)%istate = icontr(i)%istate
              basis(irot)%icontr(i)%sigma  = icontr(i)%sigma
              basis(irot)%icontr(i)%ilambda= icontr(i)%ilambda
              basis(irot)%icontr(i)%spin   = icontr(i)%spin
              basis(irot)%icontr(i)%omega  = icontr(i)%omega  !real(icontr(i)%ilambda,rk)+icontr(i)%sigma
              basis(irot)%icontr(i)%iomega = icontr(i)%iomega 
              basis(irot)%icontr(i)%ivib   = icontr(i)%ivib
              basis(irot)%icontr(i)%ilevel = icontr(i)%ilevel
              basis(irot)%icontr(i)%v      = icontr(i)%v
              basis(irot)%icontr(i)%iroot  = icontr(i)%iroot
              !
            enddo
            !
            eigen(irot,irrep)%Nlevels = 0
            eigen(irot,irrep)%Ndimen = Ntotal
            !
            basis(irot)%Ndimen = Ntotal
            !
          endif
          !
          if (job%IO_eigen=='SAVE') then
            !
            if (job%IO_eigen_ascii) then
               write(iunit,"('J = ',f8.1,' Symmetry = ',i3)") J_list(irot),irrep
            else
               write(iunit) J_list(irot),irrep
            endif
            !
          endif
          !
          if (intensity%renorm.or.intensity%bound_filter) then
            allocate(psi_vib(ngrid),vec_t(ngrid),vec0(Ntotal),stat=alloc)
            call ArrayStart('psi_vib',alloc,size(psi_vib),kind(psi_vib))
            call ArrayStart('psi_vib',alloc,size(vec_t),kind(vec_t))
            call ArrayStart('psi_vib',alloc,size(vec0),kind(vec0))
            psi_vib = 0
          endif
          !
          if (job%IO_density=='SAVE') then
            if (.not.allocated(psi_vib)) then
              allocate(psi_vib(ngrid),vec_t(ngrid),vec0(Ntotal),stat=alloc)
              call ArrayStart('psi_vib',alloc,size(psi_vib),kind(psi_vib))
            endif
          endif
          !
          if (intensity%renorm) then
            !
            ! energy re-normalisation and converstion of the units from 1/sqrt(Ang) to sqrt(cm-1)
            !
            rhonorm = sqrt(sqrt(8.0_rk*vellgt*amass*uma/planck))*1e-4
            !
            write(out,"(/'  Renormalization of unbound states (listing non-converged to sin(kr) at large r)...')")
            write(out,"(6x,'|   # |    J | p | last 3 coeffs. | St vib Lambda Spin     Sigma    Omega ivib|')")
            !
          endif
          !
          total_roots = 0
          !
          if (job%assign_v_by_count) vib_count = 0
          !
          do i=1,Nroots
            !
            !call Energy_filter(Jval,eigenval(i),irrep,passed)
            !
            if (job%isym_do(irrep)) then
              !
              select case (job%contraction)
                !
              case default
                !
                write(out,"('Error: contraction',a,' not implemented')") trim(job%contraction)
                stop 'Error: contraction is not implemented'
                !
              case ("OMEGA")
                !
                do k=1,Ntotal
                  !
                  vec(k) = sum(transform(irrep)%U(1:Nsym(irrep),k)*hsym(1:Nsym(irrep),i))
                  !
                enddo
                !
              case ("VIB")
                !
                vec = 0
                !
                do isym = 1,Nsym_
                  !
                  ilevel = transform(irrep)%irec(isym)
                  !
                  do jrrep = 1,sym%NrepresCs
                    !
                    do itau=1,Nirr(ilevel,jrrep)
                      !
                      k = ilevel2i(ilevel,jrrep)
                      !
                      jsym = ilevel2isym(ilevel,irrep)
                      !
                      vec(k) = vec(k) + hsym(isym,i)*Utransform(ilevel,jrrep,irrep)
                      !
                    enddo
                    !
                  enddo
                  !
                enddo
                !
              end select 
              !
              total_roots = total_roots + 1
              !
              ! to get the assignement we find the term with the largest contribution
              !
              imaxcontr = maxloc(hsym(:,i)**2,dim=1,mask=hsym(:,i)**2.ge.small_)
              !
              ! check if this contribution has already been used and take the second largest coefficient in this case
              !
              maxcontr = hsym(imaxcontr,i)**2
              !
              i0 = 0
              !
              loop_check_i : do
                loop_ilevel_i : do ilevel = 1,i-1
                  if (imaxcontr==QNs(ilevel)) then
                    !
                    j = maxloc(hsym(:,i)**2,dim=1,mask=hsym(:,i)**2.ge.small_.and.hsym(:,i)**2.lt.maxcontr)
                    imaxcontr = j
                    maxcontr = hsym(imaxcontr,i)**2
                    i0 = i0 + 1
                    !
                    if (i0>10) then
                      imaxcontr = maxloc(hsym(:,i)**2,dim=1,mask=hsym(:,i)**2.ge.small_)
                      exit loop_check_i
                    endif
                    !
                    cycle loop_check_i
                  endif
                enddo loop_ilevel_i
                exit loop_check_i
              enddo loop_check_i
              !
              j = imaxcontr
              QNs(i) = imaxcontr
              !
              mlevel = transform(irrep)%irec(j)
              mterm = ilevel2i(mlevel,irrep)
              !
              istate = icontr(mterm)%istate
              sigma = icontr(mterm)%sigma
              imulti = icontr(mterm)%imulti
              ilambda = icontr(mterm)%ilambda
              omega = icontr(mterm)%omega
              spini = icontr(mterm)%spin
              !v = icontr(mterm)%v
              v  = vib_count(i)
              !vib_count(i) = v
              !
              ! assign vibrational QN v based on the increasing energy for the same State-Sigma-Lambda
              if (job%assign_v_by_count) then
                !
                loop_ilevel3 : do ilevel = i-1,1,-1
                  !
                  imaxcontr_ = QNs(ilevel)
                  mlevel = transform(irrep)%irec(imaxcontr_)
                  mterm_ = ilevel2i(mlevel,irrep)
                  istate_ = icontr(mterm_)%istate
                  sigmaj = icontr(mterm_)%sigma
                  ilambda_ = icontr(mterm_)%ilambda
                  !
                  if (istate==istate_.and.ilambda==ilambda_.and.nint(sigmaj-sigma)==0) then
                    v = vib_count(ilevel)+1
                    vib_count(i) = v
                    exit loop_ilevel3
                  endif
                  !
                enddo loop_ilevel3
                !
              endif
              !
              if (action%save_eigen_J) then
                !
                eigen(irot,irrep)%vect(:,total_roots) = vec(:)
                eigen(irot,irrep)%val(total_roots) = eigenval(i)
                eigen(irot,irrep)%quanta(total_roots)%istate = istate
                eigen(irot,irrep)%quanta(total_roots)%sigma = sigma
                eigen(irot,irrep)%quanta(total_roots)%imulti = imulti
                eigen(irot,irrep)%quanta(total_roots)%ilambda = ilambda
                eigen(irot,irrep)%quanta(total_roots)%omega = omega
                eigen(irot,irrep)%quanta(total_roots)%spin = spini
                eigen(irot,irrep)%quanta(total_roots)%iparity = irrep-1
                eigen(irot,irrep)%quanta(total_roots)%igamma = irrep
                eigen(irot,irrep)%quanta(total_roots)%v = v
                eigen(irot,irrep)%quanta(total_roots)%name = trim(poten(istate)%name)
                !
                !
                if (intensity%bound_filter) then
                  !
                  ! funding unboud states
                  !
                  if (iverbose>=4) call TimerStart('Find unbound states')
                  !
                  psi_vib = 0
                  !
                  ipoint_first = grid%npoints-npoints_last+1
                  !
                  select case (job%contraction)
                    !
                  case ("OMEGA")
                    !
                    call vibrational_reduced_density_omega_fast(jval,Ntotal,totalroots,icontrvib,ipoint_first,vec,psi_vib)
                    !
                    sum_wv = sum(psi_vib(ipoint_first:grid%npoints))
                    !
                  case ("VIB")
                    !
                    !call vibrational_reduced_density_rho(Ntotal,totalroots,Nlambdasigmas,ilambdasigmas_v_icontr,&
                    !                                     ipoint_first,vec,psi_vib)
                    !
                    if (intensity%use_bound_rmax) then 
                      !
                      call calculate_state_expectation_value_of_r(Ntotal,totalroots,Nlambdasigmas,ilambdasigmas_v_icontr,&
                                                                  ipoint_first,vec,sum_wv,r_exp)
                      !
                      eigen(irot,irrep)%quanta(total_roots)%r_exp = r_exp
                      !
                    else
                      !
                      call calculate_state_expectation_value_of_r(Ntotal,totalroots,Nlambdasigmas,ilambdasigmas_v_icontr,&
                                                                   ipoint_first,vec,sum_wv)
                    endif
                    eigen(irot,irrep)%quanta(total_roots)%epsilon = sum_wv
                    !
                  end select
                  !
                  sum_wv_average = sum_wv/intensity%threshold%deltaR_dens
                  !
                  ! condition for the unbound state
                  !
                  bound_state = .true.
                  !
                  if (sum_wv>intensity%threshold%bound_density(istate).or.&
                      sum_wv_average>intensity%threshold%bound_aver_density(istate)) then
                    !
                    bound_state = .false.
                    eigen(irot,irrep)%quanta(total_roots)%bound = bound_state
                    !
                    !if (intensity%use_bound_rmax .and. r_exp<intensity%threshold%bound_rmax(istate)) then 
                    !  bound_state = .true.
                    !endif
                    !
                  endif
                  !
                  if (intensity%use_bound_rmax.and.r_exp>intensity%threshold%bound_rmax(istate)) then 
                    bound_state = .false.
                    eigen(irot,irrep)%quanta(total_roots)%bound = .false.
                  endif
                  !
                  eigen(irot,irrep)%quanta(total_roots)%bound = bound_state
                  !
                  if (iverbose>=4) call TimerStop('Find unbound states')
                  !
                  ! exclude unbound states if required
                  !
                  if ( intensity%bound.and..not.bound_state ) then
                    !
                    total_roots = total_roots-1
                    cycle
                    !
                  endif
                  !
                endif
                !
                if (intensity%renorm) then
                  !
                  ! in order to renormalize the wavefuncitons to sin(kr) at r->infty
                  ! we first need to average the eigenfunction over other degrees of freedom
                  !
                  !psi_vib = 0
                  !vec0(0) = 0
                  !vec0(1:Ntotal) = vec(1:Ntotal)
                  !
                  if (iverbose>=4) call TimerStart('Reduced vibrational density')
                  !
                  !omp parallel do private(igrid,k,k_,ivib,jvib) shared(psi_vib) schedule(guided)
                  !do igrid=1,grid%npoints
                  !do k = 1,Ntotal
                  !  ivib = icontr(k)%ivib
                  !  do k_ = 1,Ntotal
                  !     jvib = icontr(k_)%ivib
                  !     !
                  !     if (icontr(k)%ilevel==icontr(k_)%ilevel) then
                  !         !.and.&
                  !         !icontr(k)%istate==icontr(k_)%istate.and.icontr(k)%ilambda==icontr(k_)%ilambda.and.&
                  !         !icontr(k)%sigma==icontr(k_)%sigma) then
                  !         !
                  !         psi_vib(:) = psi_vib(:) + vec(k )*vibrational_contrfunc(:,ivib)*&
                  !                                   vec(k_)*vibrational_contrfunc(:,jvib)
                  !         !
                  !     endif
                  !     !
                  !  enddo
                  !enddo
                  !enddo
                  !omp end parallel do
                  !
                  !omp parallel do private(igrid,ilevel,ivib,k,vec_t,jvib,k_) shared(psi_vib) schedule(guided)
                  !do igrid=1,grid%npoints
                  !do ilevel = 1,Nlambdasigmas
                  !  !
                  !  do ivib =1,totalroots
                  !    !
                  !    k = ilambdasigmas_v_icontr(ivib,ilevel)
                  !    !
                  !    !if (k==0) cycle
                  !    !
                  !    vec_t(:) = vec0(k)*vibrational_contrfunc(:,ivib)
                  !    !
                  !    do jvib =1,totalroots
                  !       !
                  !       k_ = ilambdasigmas_v_icontr(jvib,ilevel)
                  !       !
                  !       !if (k_==0) cycle
                  !       !
                  !       psi_vib(:) = psi_vib(:) + vec_t(:)*vec0(k_)*vibrational_contrfunc(:,jvib)
                  !       !
                  !    enddo
                  !    !
                  !  enddo
                  !enddo
                  !
                  !enddo
                  !omp end parallel do
                  !
                  if (iverbose>=4) call TimerStop('Reduced vibrational density')
                  !
                  ! is this wavefunciton unboud? Check a few last points
                  !
                  npoints_last = max(10,grid%npoints/50)
                  if (npoints_last>=grid%npoints) then
                    write(out,"('wavefunciton unboud check error: too few grid points = ',i7,' use at least 50')") grid%npoints
                    stop 'wavefunciton unboud check error: too few grid points'
                  endif
                  !
                  ipoint_first = grid%npoints-npoints_last+1
                  psi_vib = 0
                  !
                  select case (job%contraction)
                    !
                  case ("OMEGA")
                    !
                    call vibrational_reduced_density_omega_fast(jval,Ntotal,totalroots,icontrvib,ipoint_first,vec,psi_vib)
                    !
                  case ("VIB")
                    !
                    call vibrational_reduced_density_rho(Ntotal,totalroots,Nlambdasigmas,ilambdasigmas_v_icontr,&
                                                         ipoint_first,vec,psi_vib)
                    !
                  end select
                  !
                  sum_wv = sum(psi_vib(grid%npoints-npoints_last+1:grid%npoints))
                  !
                  ! condition for the unbound state
                  !
                  if (sum_wv>sqrt(small_)) then
                    !
                    if (iverbose>=4) call TimerStart('Find amplitudes of unbound wavefuncs')
                    !
                    ! energy of the unbound state aboove the asympote energy
                    !
                    energy_unbound_sqrsqr = sqrt(sqrt(max(eigenval(i) - poten(istate)%asymptote,0.0_rk)))
                    !
                    ! inspect maxima of the |wavefucntion(r)|^2 at large distances and identify unboud states
                    !
                    psi1 = 0
                    psi2 = psi_vib(grid%npoints)
                    amplit1 = 0
                    amplit2 = 0
                    amplit3 = 0
                    diff = 0
                    !
                    icount_max = 0
                    !
                    !omp parallel do private(k,psi1,psi2,amplit1,amplit2,amplit3,diff) schedule(guided) max(3,grid%npoints/2)
                    loop_gid_dens : do k=grid%npoints-2,3,-1
                      !
                      psi1=psi2
                      !
                      select case (job%contraction)
                        !
                      case ("OMEGA")
                        !
                        psi2 = vibrational_reduced_density_omega(jval,k,Ntotal,totalroots,npoints_last,icontrvib,vec,psi_vib)
                        !
                      case ("VIB")
                        psi2=vibrational_reduced_density(k,Ntotal,totalroots,Nlambdasigmas,ilambdasigmas_v_icontr,npoints_last,&
                                                                   vec,psi_vib)
                        !
                      end select
                      !
                      if (k<=grid%npoints-npoints_last) then
                        !
                        psi_vib(k) = psi2
                        !
                      endif
                      !
                      if ( psi2>100.0*small_.and.psi1>psi2.and.psi1>psi_vib(k+2) ) then
                        !
                        icount_max = icount_max + 1
                        !
                        amplit1 = amplit2
                        amplit2 = amplit3
                        amplit3 = psi1
                        !
                        diff = abs(amplit2-amplit1)
                        !
                        if (icount_max>2) exit  loop_gid_dens
                        !
                      endif
                    enddo loop_gid_dens
                    !omp end parallel do
                    !
                    if (iverbose>=4) call TimerStop('Find amplitudes of unbound wavefuncs')
                    !
                    if (all((/amplit1,amplit2,amplit3/)>1000*small_)) then
                      !
                      ! now we renormalize wavefunctions that oscilate at large r to 1 at the last amplitude
                      ! and to the density states, see Le Roy J. Chem. Phys. 65, 1485 (1976)
                      !
                      vec(:) = vec(:)/sqrt(amplit3)*rhonorm/energy_unbound_sqrsqr
                      !
                      eigen(irot,irrep)%vect(:,total_roots) = vec(:)
                      !
                      if (diff>1e-10) then
                        !
                        write(out,'(2x,i8,1x,f8.1,1x,i2,1x,3e12.5,1x,i3,1x,i3,1x,i3,1x,f8.1,1x,f8.1,1x,f8.1,1x,i4)') &
                          total_roots,J_list(irot),irrep-1,amplit1,amplit2,amplit3 !,icontr(k)%istate,&
                          !icontr(k)%v,icontr(k)%ilambda,&
                          !icontr(k)%spin,icontr(k)%sigma,icontr(k)%omega,icontr(k)%ivib
                        !
                      endif
                      !
                    endif
                    !
                  endif
                  !
                endif
                !
              endif
              !
              if (present(quantaout)) then
                if (nener_total<=size(enerout,dim=3)) then
                  !
                  ! in order to use the number of nodes as for the vibrational assignement
                  ! we first need to average the eigenfunction over other degrees of freedom
                  !
                  !psi_vib = 0
                      !!
                  !do k = 1,Ntotal
                  !  ivib = icontr(k)%ivib
                  !  do k_ = 1,Ntotal
                  !     jvib = icontr(k_)%ivib
                  !     !
                  !     if (icontr(k)%istate==icontr(k_)%istate.and.icontr(k)%ilambda==icontr(k_)%ilambda.and.icontr(k)%sigma==icontr(k_)%sigma) then
                  !       !
                  !       psi_vib(:) = psi_vib(:) + vec(k)*vec(k_)*contrfunc(:,ivib)*contrfunc(:,jvib)
                  !       !
                  !     endif
                  !     !
                  !  enddo
                  !enddo
                  !
                  ! Now we can count zeros
                  !
                  !numnod=0
                  !do k=2,ngrid-1
                  !   if (psi_vib(k)<-small_) then
                  !      write(out,"('psi_vib is negative = ',i6,g12.4)") k,psi_vib(k)
                  !      stop 'psi_vib negative'
                  !   endif
                  !   if ( psi_vib(k)<1e-4.and.&
                  !       (psi_vib(k-1)>sqrt(small_).and.psi_vib(k-1)>sqrt(small_)).and.&
                  !       (psi_vib(k)<psi_vib(k-1).and.psi_vib(k)<psi_vib(k+1)) ) then
                  !      numnod=numnod+1
                  !   endif
                  !enddo
                  !
                  !v = quantaout(irot,irrep,nener_total)%v
                  !if (numnod/=v) then
                  !  write(out,"('total_roots,v,numnod = ',3i8)") total_roots,v,numnod
                  !endif
                  !
                endif
              endif
              !
              if (job%IO_eigen=='SAVE') then
                !
                if (job%IO_eigen_ascii) then
                  write(iunit,"('Root = ',i9,' Size = ',i9)") total_roots,size(vec)
                  do k = 1,size(vec)
                     write(iunit,'(e20.12)') vec(k)
                  enddo
                else
                  write(iunit) total_roots,vec
                endif
              endif
              !
              if (job%IO_density=='SAVE') then
                !
                psi_vib = 0 
                !
                select case (job%contraction)
                  !
                case ("OMEGA")
                  !
                  call vibrational_reduced_density_omega_fast(jval,Ntotal,totalroots,icontrvib,1_ik,vec,psi_vib)
                  !
                case ("VIB")
                  !
                  call vibrational_reduced_density_rho(Ntotal,totalroots,Nlambdasigmas,ilambdasigmas_v_icontr,&
                                                       1_ik,vec,psi_vib)
                  !
                end select
                !
                ! we remove the normalisation factor from the reduced density so that now sum( psi_vib(i)*hstep ) = 1
                psi_vib = psi_vib/hstep
                !
                do k = 1,grid%npoints
                  write(vibunit,'(e20.12," ||",1x,f8.1,1x,i2,i8)') psi_vib(k),J_list(irot),irrep-1,i
                enddo
                !
              endif
              !
            endif
            !
          enddo
          !
          if (allocated(psi_vib)) then
            deallocate(psi_vib,vec_t,vec0)
            call ArrayStop('psi_vib')
          endif
          !
          if (action%save_eigen_J) then
            !
            eigen(irot,irrep)%Nlevels = total_roots
            !
          endif
          !
          if (iverbose>=4) call TimerStop('Prepare_eigenfuncs_for_intens')
          !
        endif
        !
        deallocate(QNs)
        call ArrayStop('QNs')
        !
        deallocate(vib_count)
        call ArrayStop('vib_count')
        !
        deallocate(hsym,eigenval)
        call ArrayStop('hsym')
        call ArrayStop('eigenval')
        !
        if (present(nenerout)) nenerout(irot,irrep) = nener_total
        !
      enddo
      !
      if (iverbose>=2) write(out,'(/"Zero point energy (ZPE) = ",f20.12)') job%ZPE
      !
      if (allocated(iswap)) then
        deallocate(iswap)
        call ArrayStop('iswap-vec')
      endif
      !
      if (allocated(vec)) then
        deallocate(vec)
        call ArrayStop('vec')
      endif
      !
      if (allocated(Nirr)) then
        deallocate(Nirr)
        call ArrayStop('Nirr')
      endif
      !
      if (allocated(ilevel2isym)) then
         deallocate(tau,ilevel2isym)
      endif
      !
      if (allocated(ilevel2i)) then
         deallocate(ilevel2i)
        call ArrayStop('ilevel2i')
      endif
      !
      if (associated(transform(1)%matrix)) then
         deallocate(transform(1)%matrix,transform(2)%matrix)
      endif
      !
      if (trim(job%contraction)=="OMEGA") then 
        if (associated(transform(1)%U)) then
           deallocate(transform(1)%U,transform(2)%U)
        endif
      endif
      !
      if (associated(transform(1)%irec)) then
         deallocate(transform(1)%irec,transform(2)%irec)
      endif
      !
      call ArrayStop('transform')
      !
      if (allocated(Utransform)) then
        deallocate(Utransform)
        call ArrayStop('Utransform')
      endif
      !
      if (allocated(HmatxU)) then
        deallocate(HmatxU)
      endif
      !
      if (allocated(Hsym_)) then
        deallocate(Hsym_)
      endif
      !
      deallocate(hmat)
      call ArrayStop('hmat')
      !
      deallocate(icontr)
      !
      if (allocated(ilambdasigmas_v_icontr)) then
        deallocate(ilambdasigmas_v_icontr)
        call ArrayStop('ilambdasigmas_v_icontr')
      endif
      !
      if (iverbose>=4) call MemoryReport
      !
    enddo loop_jval
    !
    if (job%IO_eigen=='SAVE') then
      !
      if (.not.job%IO_eigen_ascii) then
        write(iunit) 'eigenvectors-chk/end'
      endif     
      !
      close(unit = iunit, status='keep')
      !
      if (action%save_eigen_J) then 
         !
         filename =  trim(job%eigenfile%vectors)//'_values.chk'
         write(ioname, '(a, i4)') 'Eigenvalues file '
         call IOstart(trim(ioname),iunit)
         open(unit = iunit, action = 'write',status='replace' , file = filename)
         !
         write(iunit,'(" Molecule = ",a,1x,a)' ) symbol1,symbol2
         write(iunit,'(" masses   = ",2f20.12)') m1,m2
         write(iunit,'(" Nroots   = ",i8)') Nroots
         write(iunit,'(" Nbasis   = ",i8)') totalroots
         write(iunit,'(" Nestates = ",i8)') nestates
         write(iunit,'(" Npoints   = ",i8)') grid%npoints
         write(iunit,'(" range   = ",2f14.7)') grid%rmin,grid%rmax
         write(iunit,'(" nJs     = ",i8)') nJ
         write(iunit,'(" Jrange  = ",2(1x,f8.5))') jmin,jmax
         !
         do k =1,nestates
           write(iunit, '(a,", ")',advance='no') trim(poten(k)%name)
         enddo
         !
         write(iunit,'(a)') '   <- States'
         !
         write(fmt_,'(A,i0,a,a)') "(i12,1x,f17.",10,",1x,f8.1,1x,i4,",&
                      "1x,i4,1x,a10,1x,i7,1x,i2,1x,f8.1,1x,f8.1,1x,f8.1,1x,1x,i3,1x,i7,1x,L2,f12.5,2x,g12.5)"
         !
         do irot = 1,nJ
           !
           jval = J_list(irot)
           !
           do igamma=1,sym%NrepresCs
             !
             nlevels = eigen(irot,igamma)%Nlevels
             !
             !dimen = eigen(indI,igammaI)%Ndimen
             !
             write(iunit,"(i12,2x,'<- Nlevels')") nlevels
             write(iunit,"(i12,2x,'<- Ndimen')") eigen(irot,igamma)%Ndimen
             !
             do iroot = 1, nlevels
                !
                quanta_state => eigen(irot,igamma)%quanta(iroot)
                !
                write(iunit,fmt_) & 
                   iroot,eigen(irot,igamma)%val(iroot),jval,igamma,quanta_state%istate,trim(quanta_state%name),&
                   quanta_state%v,quanta_state%ilambda,quanta_state%sigma,quanta_state%omega,quanta_state%spin,&
                   quanta_state%imulti,quanta_state%ivib,quanta_state%bound,quanta_state%r_exp,quanta_state%epsilon
                !
             enddo
           enddo
           !
         enddo
         !
         write(iunit,"('End of eigenvalues')")
         !
         close(unit = iunit, status='keep')
         !
      endif
      !
    endif
    !
    if (job%IO_density=='SAVE') then
      !
      write(vibunit,"('End of Densities')")
      !
      close(unit = vibunit, status='keep')
      !
    endif
    !
    if (allocated(kinmat)) then
      deallocate(kinmat)
      call ArrayStop('kinmat')
    endif
    !
    if (allocated(kinmat1)) then
      deallocate(kinmat1)
      call ArrayStop('kinmat1')
    endif
    !
    if (allocated(contrenergy)) then
      deallocate(contrenergy)
      call ArrayStop('contrenergy')
    endif
    !
    if (allocated(icontrvib)) then
      deallocate(icontrvib)
      call ArrayStop('icontrvib')
    endif
    !
    deallocate(J_list)
    !
    if (allocated(Omega_grid)) then
      !
      do iomega=1,Nomegas
        !
        deallocate(Omega_grid(iomega)%energy,Omega_grid(iomega)%vector,Omega_grid(iomega)%qn,stat=alloc)
        if (alloc/=0) stop 'Omega_grid(iomega)%fields cannot be deallocated'
        deallocate(Omega_grid(iomega)%basis,stat=alloc)
        if (alloc/=0) stop 'Omega_grid(iomega)%basis cannot be deallocated'
        deallocate(Omega_grid(iomega)%mat,stat=alloc)
        if (alloc/=0) stop 'Omega_grid(iomega)%mat cannot be deallocated'
        !
      enddo
      !
      call ArrayStop('omegamat_grid')
      !
      deallocate(Omega_grid,stat=alloc)
      if (alloc/=0) stop 'Omega_grid cannot be deallocated'
      !
    endif
    !
    if (job%print_rovibronic_energies_to_file ) close(u2)
    !
  end subroutine duo_j0

  

  subroutine Compute_rovibronic_Hamiltonian_in_lambda_sigma_representation(iverbose,jval,ngrid,Ntotal,Nlambdasigmas,&
                                                                           sc,icontr,contrenergy,Nspin_max,multi_max,threej,hmat)
    !
    implicit none
    !
    integer(ik),intent(in)   :: iverbose,ngrid,Ntotal,Nlambdasigmas,Nspin_max,multi_max
    real(rk),intent(in)      :: sc,jval
    type(quantaT),intent(in) :: icontr(Ntotal)
    real(rk),intent(in)      :: contrenergy(ngrid*Nestates)
    real(rk),intent(in)      :: threej(0:Nspin_max,2,0:Nspin_max,1:multi_max,-2:2)
    real(rk),intent(out)     :: hmat(Ntotal,Ntotal)
    !    
    integer(ik) ::i,ivib,ilevel,istate,imulti,ilambda,v_i,j,jvib,jlevel,jstate,jmulti,jlambda,v_j
    integer(ik) :: ibobrot,isr,iL2,idiab,iNAC,iss,isso,ilxly,ild,istate_,jstate_,ilambda_we,jlambda_we,iso,&
                   ilambda_,jlambda_,itau,isigma2,isigmav,ipermute,ibobvib,ieta,n_S,n_J,m_ld,two_L
    integer(ik) :: alloc
    real(rk)    :: omegai,sigmai,spini,sigmaj,omegaj,spinj,f_nac
    real(rk)    :: erot,f_rot,f_bobrot,f_ss,f_sr,f_l2,f_diabatic,q_we,three_j_ref,three_j_,SO,f_s,f_t,f_grid,f_s2,f_s1,f_lo,&
                   sigmai_,sigmaj_,sigmai_we,sigmaj_we,spinj_,spini_,omegai_,omegaj_,f_o2,f_o1,f_l,three_j__,f_bobvib,&
                   s_sq,sig_sq,f_val,f_j,jval_sq
    !
    character(len=250),allocatable :: printout(:)
    character(cl)         :: printout_
    type(fieldT),pointer  :: field

    !    
    allocate(printout(Nlambdasigmas),stat=alloc) ; if (alloc/=0) stop 'cannot allocate printout'
    printout = ''
    !
    if (iverbose>=4) call MemoryReport
    !
    hmat = 0
    jval_sq = jval*(jval+1.0_rk)
    !
    if (iverbose>=4) call TimerStart('Construct the hamiltonian')
    !
    if (iverbose>=3) write(out,'(/"Construct the hamiltonian matrix")')
    !
    !$omp parallel do private(i,ivib,ilevel,istate,sigmai,imulti,ilambda,omegai,spini,v_i,j,jvib,jlevel,jstate,sigmaj,jmulti,&
    !$omp & jlambda,omegaj,spinj,v_j,f_rot,ibobrot,field,f_bobrot,erot,iss,f_ss,isr,f_sr,ibobvib,f_bobvib,iL2,f_l2,idiab,&
    !$omp & ipermute,istate_,jstate_,f_diabatic,iNAC,f_nac,q_we,three_j_ref,ilambda_we,spini_,spinj_,sigmai_we,sigmaj_we,&
    !$omp & jlambda_we,isigma2,sigmai_,sigmaj_,three_j_,SO,ilambda_,jlambda_,omegai_,omegaj_,itau,isso,&
    !$omp & f_s,f_t,isigmav,f_grid,iso,ilxly,f_l,ild,f_s2,f_s1,f_lo,f_o2,f_o1,printout_,&
    !$omp & ieta,n_S,n_J,m_ld,two_L,s_sq,sig_sq,f_val,f_j) shared(hmat) schedule(guided)    
    do i = 1,Ntotal
      !
      ivib = icontr(i)%ivib
      ilevel = icontr(i)%ilevel
      !
      istate = icontr(i)%istate
      sigmai = icontr(i)%sigma
      imulti = icontr(i)%imulti
      ilambda = icontr(i)%ilambda
      omegai = icontr(i)%omega
      spini = icontr(i)%spin
      v_i = icontr(i)%v
      !
      ! the diagonal contribution is the energy from the contracted vibrational solution
      !
      hmat(i,i) = contrenergy(ivib)
      !
      if (trim(poten(istate)%integration_method)=="NUMEROV") cycle
      !
      do j =i,Ntotal
        !
        jvib = icontr(j)%ivib
        jlevel = icontr(j)%ilevel
        jstate = icontr(j)%istate
        sigmaj = icontr(j)%sigma
        jmulti = icontr(j)%imulti
        jlambda = icontr(j)%ilambda
        omegaj = icontr(j)%omega
        spinj = icontr(j)%spin
        v_j = icontr(j)%v
        !
        if (iverbose>=6) write(out,'("ilevel,ivib = ",2(i0,2x) )') ilevel,ivib
        !
        ! the centrifugal factor will be needed for different terms
        !
        f_rot=brot(1)%matelem(ivib,jvib)
        !
        ! BOB centrifugal (rotational) term, i.e. a correction to f_rot
        !
        do ibobrot = 1,Nbobrot
          if (bobrot(ibobrot)%istate==istate.and.bobrot(ibobrot)%jstate==jstate.and.istate==jstate) then
            field => bobrot(ibobrot)
            f_bobrot = field%matelem(ivib,jvib)
            f_rot = f_rot + f_bobrot
            exit
          endif
        enddo
        !
        !if (action%RWF) then
        !  if (istate>Nrefstates.or.jstate>Nrefstates) cycle
        !endif
        !
        !if (trim(poten(jstate)%integration_method)=="NUMEROV") cycle
        !
        ! diagonal elements
        !
        if (ilevel==jlevel) then
          !                                             ! L Lodi -job%diag_L2_fact is either zero or one
          erot = f_rot*( Jval*(Jval+1.0_rk) - omegai**2 -job%diag_L2_fact*real(ilambda**2,rk)  &
                        +   spini*(spini+1.0_rk) - sigmai**2 )
          !
          ! add the diagonal matrix element to the local spin-rotational matrix hmat
          hmat(i,j) = hmat(i,j) + erot
          !
          ! print out the internal matrix at the first grid point
          if (zDebug) then
            if(iverbose>=4.and.abs(hmat(i,j)) >small_) then
              !$omp critical
              write(printout(ilevel),'(A, F15.3,A)') "RV=", hmat(i,j)/sc, "; "
              !$omp end critical
            endif
          endif
          !
          ! Diagonal spin-spin term
          !
          do iss = 1,Nss
            if (spinspin(iss)%istate==istate.and.spinspin(iss)%jstate==jstate.and.istate==jstate) then
              field => spinspin(iss)
              f_ss = field%matelem(ivib,jvib)*(3.0_rk*sigmai**2-spini*(spini+1.0_rk))*sc
              hmat(i,j) = hmat(i,j) + f_ss
              if (zDebug) then
                if(iverbose>=4.and.abs(hmat(i,j)) >small_) then
                  write(printout(ilevel),'(A, F15.3,A)') "SS=", hmat(i,j)/sc, "; "
                endif
              endif

              exit
            endif
          enddo
          !
          ! print out the internal matrix at the first grid point
          !
          ! Diagonal spin-rotation term
          !
          do isr = 1,Nsr
            if (spinrot(isr)%istate==istate.and.spinrot(isr)%jstate==jstate.and.istate==jstate) then
              field => spinrot(isr)
              f_sr = field%matelem(ivib,jvib)*(sigmai**2-spini*(spini+1.0_rk))*sc
              hmat(i,j) = hmat(i,j) + f_sr
              exit
            endif
          enddo
          !
          ! BOB vibrational (alpha) term, i.e. a correction to d^2/dr^2 
          do ibobvib = 1,Nbobvib
            if (bobvib(ibobvib)%istate==istate.and.bobvib(ibobvib)%jstate==jstate.and.istate==jstate) then
              field => bobvib(ibobvib)
              f_bobvib = field%matelem(ivib,jvib)
              hmat(i,j) = hmat(i,j) + f_bobvib
              ! print out the internal matrix at the first grid point
              if (zDebug) then 
                if (iverbose>=4.and.abs(f_bobvib)>small_) then
                  !$omp critical
                  write(printout_,'(i3,"-BV",i3)') idiab,ilevel
                  printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                  write(printout_,'(g12.4)') f_bobvib/sc
                  printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                  !$omp end critical
                endif
              endif

              exit
            endif
          enddo
          !
          ! Higher-order diagonal spin-orbit (eta) and spin-spin (theta) terms (Brown et al. 1987 Eq. 16)
          s_sq = spini*(spini+1.0_rk)
          sig_sq = sigmai*sigmai
          do ieta = 1,Nso_eta
            if (spinorbit_eta(ieta)%istate==istate.and.spinorbit_eta(ieta)%jstate==istate) then
              field => spinorbit_eta(ieta)
              f_val = field%matelem(ivib,jvib)*real(ilambda,rk)*sigmai*(sig_sq-(3.0_rk*s_sq-1.0_rk)/5.0_rk)*sc
              hmat(i,j) = hmat(i,j) + f_val
              exit
            endif
          enddo
          do ieta = 1,Nss_theta
            if (spinspin_theta(ieta)%istate==istate.and.spinspin_theta(ieta)%jstate==istate) then
              field => spinspin_theta(ieta)
              f_val = field%matelem(ivib,jvib)*(1.0_rk/12.0_rk)*&
                      (35.0_rk*sig_sq*sig_sq-30.0_rk*s_sq*sig_sq+25.0_rk*sig_sq-6.0_rk*s_sq+3.0_rk*s_sq*s_sq)*sc
              hmat(i,j) = hmat(i,j) + f_val
              exit
            endif
          enddo
          !
        endif
        !
        ! Non diagonal L2 term
        !
        do iL2 = 1,Nl2
          if (L2(iL2)%istate==istate.and.L2(iL2)%jstate==jstate.and.istate/=jstate) then
            field => L2(iL2)
            f_l2 = f_rot*field%matelem(ivib,jvib)
            hmat(i,j) = hmat(i,j) + f_l2
            exit
          endif
        enddo
        !
        ! Diabatic non-diagonal contribution  term
        !
        do idiab = 1,Ndiabatic
          !
          if (ilambda/=jlambda.or.nint(spini-spinj)/=0.or.nint(sigmai-sigmaj)/=0 ) cycle
          !
          field => diabatic(idiab)
          !
          do ipermute  = 0,1
            !
            if (ipermute==0) then
              !
              istate_ = field%istate
              jstate_ = field%jstate
              !
            else  ! permute
              !
              jstate_ = field%istate
              istate_ = field%jstate
              !
            endif
            !
            ! the permutation makes sense only for non diagonal <State,Lambda,Spin|F|State',Lambda',Spin'>
            ! otherwise it will cause a double counting:
            !
            if (ipermute==1.and.istate_==jstate_) cycle
            !
            ! check if we are at the right electronic states
            if( istate/=istate_.or.jstate/=jstate_ ) cycle
            !
            f_diabatic = field%matelem(ivib,jvib)*sc
            hmat(i,j) = hmat(i,j) + f_diabatic
            !
            ! print out the internal matrix at the first grid point
            if (zDebug) then 
              if (iverbose>=4.and.abs(f_diabatic)>small_) then
                !$omp critical
                write(printout_,'(i3,"-DIA",2i3)') idiab,ilevel,jlevel
                printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                write(printout_,'(g12.4)') f_diabatic/sc
                printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                !$omp end critical
              endif
            endif
            !
            exit
            !
          enddo
          !
        enddo
        !
        ! NAC non-diagonal contribution  term
        !
        do iNAC = 1,Nnac
          !
          !selection rules
          !
          if (ilambda/=jlambda.or.nint(spini-spinj)/=0.or.nint(sigmai-sigmaj)/=0 ) cycle
          !
          field => nac(iNAC)
          !
          do ipermute  = 0,1
            !
            if (ipermute==0) then
              !
              istate_ = field%istate
              jstate_ = field%jstate
              !
            else  ! permute
              !
              jstate_ = field%istate
              istate_ = field%jstate
              !
            endif
            !
            ! the permutation makes sense only for non diagonal <State,Lambda,Spin|F|State',Lambda',Spin'>
            ! otherwise it will cause a double counting:
            !
            if (ipermute==1.and.istate_==jstate_) cycle
            !
            ! check if we are at the right electronic states
            if( istate/=istate_.or.jstate/=jstate_ ) cycle
            !
            f_nac = (field%matelem(ivib,jvib)-field%matelem(jvib,ivib))
            if (ipermute==1) f_nac = -f_nac
            hmat(i,j) = hmat(i,j) + f_nac
            !
            ! print out the internal matrix at the first grid point
            if (zDebug) then
              if (iverbose>=4.and.abs(hmat(i,j))>small_) then
                !$omp critical
                write(printout_,'(i3,"-NC",2i3)') iNAC,ilevel,jlevel
                printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                write(printout_,'(g12.4)') f_nac/sc
                printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                !$omp end critical
              endif
            endif
            !
            exit
            !
          enddo
          !
        enddo
        !
        !  Non-diagonal spin-spin term
        !
        loop_iss : do iss = 1,Nss
          !
          if ( spinspin(iss)%istate/=istate.or.spinspin(iss)%jstate/=jstate.or.&
              spinspin(iss)%istate==spinspin(iss)%jstate ) cycle
          !
          field => spinspin(iss)

          ! The selection rules are (Lefebvre-Brion and Field, Eq. (3.4.50)):
          ! Delta J = 0 ; Delta Omega  = 0 ; g<-/->u; e<->f; Sigma+<->Sigma-;
          ! Delta S = 0 or Delta S = 1 ; Delta Lambda = Delta Sigma = 0 or Delta Lambda = - Delta Sigma = +/- 1
          !
          if (nint(omegai-omegaj)/=0.or.nint(spini-spinj)>2 ) cycle
          !if ( ilambda==0.and.jlambda==0.and.poten(istate)%parity%pm==poten(jstate)%parity%pm ) cycle
          !if ( poten(istate)%parity%gu/=0.and.poten(istate)%parity%gu/=poten(jstate)%parity%gu ) cycle
          !
          do ipermute  = 0,1
            !
            if (ipermute==0) then
              !
              istate_ = field%istate ; ilambda_we = field%lambda  ; sigmai_we = field%sigmai ; spini_ = field%spini
              jstate_ = field%jstate ; jlambda_we = field%lambdaj ; sigmaj_we = field%sigmaj ; spinj_ = field%spinj
              !
            else  ! permute
              !
              jstate_ = field%istate ; jlambda_we = field%lambda  ; sigmaj_we = field%sigmai ; spinj_ = field%spini
              istate_ = field%jstate ; ilambda_we = field%lambdaj ; sigmai_we = field%sigmaj ; spini_ = field%spinj
              !
            endif
            ! proceed only if the spins of the field equals the corresponding <i| and |j> spins of the current matrix elements.
            ! otherwise skip it:
            if ( nint(spini_-spini)/=0.or.nint(spinj_-spinj)/=0 ) cycle
            !
            ! however the permutation makes sense only for non diagonal <State,Lambda,Spin|F|State',Lambda',Spin'>
            ! otherwise it will cause a double counting:
            !
            if (ipermute==1.and.istate_==jstate_.and.ilambda_we==jlambda_we.and.nint(sigmai_we-sigmaj_we)==0.and. &
                nint(spini_-spinj_)==0) cycle
            !
            ! check if we are at the right electronic states
            if( istate/=istate_.or.jstate/=jstate_ ) cycle
            !
            ! We apply the Wigner-Eckart theorem to reconstruct all combinations of <Lamba Sigma |HSS|Lamba Sigma' >
            ! connected with the reference (input) <Lamba Sigma_r |HSS|Lamba Sigma_r' > by this theorem.
            ! Basically, we loop over Sigma (Sigma = -S..S).  The following 3j-symbol for the reference states will
            ! be conidered:
            ! / Si      k  Sj     \    k  = 2
            ! \ -Sigmai q  Sigmaj /    q  = Sigmai - Sigmaj
            !
            ! reference q from Wigner-Eckart
            q_we = sigmai_we-sigmaj_we
            !
            ! We should consider also a permutation <State',Lambda',Spin'|F|State,Lambda,Spin> if this makes a change.
            ! This could be imortant providing that we constrain the i,j indexes to be i<=j (or i>=j).
            ! We also assume that the matrix elements are real!
            !
            ! First of all we can check if the input values are not unphysical and consistent with Wigner-Eckart:
            ! the corresponding three_j should be non-zero:
            three_j_ref = three_j(spini_, 2.0_rk, spinj_, -sigmai_we, q_we, sigmaj_we)
            !
            !if ( abs( three_j_ref-threej(int(spini_),2.0_rk,-int(sigmai_we),nint(spinj_-spini_),nint(q_we)) )>sqrt(small_) ) then
            !   write(out,"('Error three_j_ref',f18.8,'  ',5f12.1)") three_j_ref,spini_,spinj_,sigmai_we,q_we,sigmaj_we
            !endif
            !
            if (zDebug) then
              if (abs(three_j_ref)<small_) then
                 write(out,"('The Spin-spin field ',2i3,' is incorrect according to Wigner-Eckart, three_j = 0 ')") &
                   field%istate,field%jstate
                 write(out,"('Check S_i, S_j, Sigma_i, Sigma_j =  ',4f9.2)") spini_,spinj_,sigmai_we,sigmaj_we
                 stop "The S_i, S_j, Sigma_i, Sigma_j are inconsistent"
              endif
            end if
            !
            ! Also check the that the SS is consistent with the selection rules for SS
            !
            if (zDebug) then
              if (( &
                  ilambda_we-jlambda_we+nint(sigmai_we-sigmaj_we) /= 0 &
                  .or. nint(spini_-spinj_) > 2 &
                  .or. ( &
                    ilambda_we==0 &
                    .and. jlambda_we==0 &
                    .and. poten(field%istate)%parity%pm /= poten(field%jstate)%parity%pm &
                  ) &
                  .or. ( (ilambda_we-jlambda_we) /= -nint(sigmai_we-sigmaj_we) ) &
                  .or. abs(ilambda_we-jlambda_we) > 2 &
                  .or. abs(nint(sigmai_we-sigmaj_we)) > 2 &
                  .or. ( &
                    poten(field%istate)%parity%gu /= 0 &
                    .and. poten(field%istate)%parity%gu /= poten(field%jstate)%parity%gu &
                  ) &
                ) ) then
                !
                write(out,"('The quantum numbers of the spin-spin field ',2i3,' are inconsistent" // &
                      " with SS selection rules: ')") field%istate,field%jstate
                write(out,"('Delta J = 0 ; Delta Omega  = 0 ; g<-/->u; e<-/->f; Sigma+<->Sigma-; " // &
                      "Delta S = 0 or Delta S = 1,2 ; Delta Lambda = Delta Sigma = 0 or Delta Lambda = - Delta Sigma = +/- 2')")
                write(out,"('Check S_i, S_j, Sigma_i, Sigma_j, lambdai, lambdaj =  ',4f9.2,2i4)") &
                  spini_,spinj_,sigmai_we,sigmaj_we,ilambda_we,jlambda_we
                stop "The S_i, S_j, Sigma_i, Sigma_j lambdai, lambdaj are inconsistent with selection rules"
              endif
              !
            endif
            !
            do isigma2 = -nint(2.0*spini_),nint(2.0*spini_),2
              !
              ! Sigmas from Wigner-Eckart
              sigmai_ = real(isigma2,rk)*0.5_rk
              sigmaj_ = sigmai_ - q_we
              !
              ! three_j for current Sigmas
              three_j_ = three_j(spini_, 2.0_rk, spinj_, -sigmai_, q_we, sigmaj_)
              !
              ! current value of the SO-matrix element from Wigner-Eckart
              SO = (-1.0_rk)**(sigmai_-sigmai_we)*three_j_/three_j_ref*field%matelem(ivib,jvib)
              !
              ! We should also take into account that Lambda and Sigma can change sign
              ! since in the input we give only a unique combination of matrix elements, for example
              ! < 0 0 |  1  1 > is given, but < 0 0 | -1 -1 > is not, assuming that the program will generate the missing
              ! combinations.
              !
              ! In order to recover other combinations we apply the symmetry transformation
              ! laboratory fixed inversion which is equivalent to the sigmav operation
              !                    (sigmav= 0 correspond to the unitary transformation)
              do isigmav = 0,1
                !
                ! sigmav is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
                ! avoid the double counting.
                if( isigmav==1.and.nint( abs( 2.0*sigmai_ )+ abs( 2.0*sigmaj_ ) )+abs( ilambda_we )+abs( jlambda_we )==0 ) &
                  cycle
                !
                ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
                ilambda_ = ilambda_we*(-1)**isigmav
                jlambda_ = jlambda_we*(-1)**isigmav
                sigmai_ = sigmai_*(-1.0_rk)**isigmav
                sigmaj_ = sigmaj_*(-1.0_rk)**isigmav
                !
                omegai_ = sigmai_+real(ilambda_)
                omegaj_ = sigmaj_+real(jlambda_)
                !
                ! Check So selection rules
                if ( ( ilambda_-jlambda_)/=-nint(sigmai_-sigmaj_).or.abs(sigmai_-sigmaj_)>1.or.omegai_/=omegaj_ ) cycle
                !
                ! proceed only if the quantum numbers of the field equal
                ! to the corresponding <i| and |j> quantum numbers of the basis set. otherwise skip it:
                if ( nint(sigmai_-sigmai)/=0.or.nint(sigmaj_-sigmaj)/=0.or.ilambda_/=ilambda.or.jlambda_/=jlambda ) cycle
                !
                f_ss = SO*sc
                !
                ! the result of the symmetry transformtaion applied to the <Lambda,Sigma|HSO|Lambda',Sigma'> only
                if (isigmav==1) then
                  !
                  ! still not everything is clear here: CHECK!
                  !
                  itau = -ilambda_-jlambda_ +nint(spini_-sigmai_)+nint(spinj_-sigmaj_) !+nint(jval-omegai)+(jval-omegaj)
                  !
                  !itau = nint(spini_-sigmai_)+nint(spinj_-sigmaj_) ! +nint(jval-omegai)+(jval-omegaj)
                  !
                  !itau = 0
                  !
                  if (ilambda_==0.and.poten(istate)%parity%pm==-1) itau = itau+1
                  if (jlambda_==0.and.poten(jstate)%parity%pm==-1) itau = itau+1
                  !
                  f_ss = f_ss*(-1.0_rk)**(itau)
                  !
                endif
                !
                ! double check
                if ( zDebug) then
                  if (nint(omegai-omegai_)/=0 .or. nint(omegaj-omegaj_)/=0 ) then
                     write(out,'(A,f8.1," or omegaj ",f8.1," do not agree with stored values ",f8.1,1x,f8.1)') &
                       "SO: reconsrtucted omegai", omegai_,omegaj_,omegai,omegaj
                     stop 'SO: wrongly reconsrtucted omegai or omegaj'
                  endif
                endif
                !
                ! we might end up in eilther parts of the matrix (upper or lower),
                ! so it is safer to be general here and
                ! don't restrict to lower part as we have done above
                !
                hmat(i,j) = hmat(i,j) + f_ss
                !
                !hmat(j,i) = hmat(i,j)
                !
                ! print out the internal matrix at the first grid point
                if (zDebug) then
                  if (iverbose>=4.and.abs(hmat(i,j))>small_) then
                    !$omp critical
                    write(printout_,'(i3,"-SS",2i3)') iss,ilevel,jlevel
                    printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                    write(printout_,'(g12.4)') f_ss/sc
                    printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                    !$omp end critical
                  endif
                endif
                !
                cycle loop_iss
                !
              enddo
            enddo
          enddo
          !
        enddo loop_iss
        !
        do isso = 1,Nsso
          !
          if (spinspino(isso)%istate==istate.and.spinspino(isso)%jstate==jstate.and.&!istate==jstate.and.&
              abs(nint(sigmaj-sigmai))==1.and.(ilambda-jlambda)==nint(sigmaj-sigmai)) then
            !
            field => spinspino(isso)
            !
            f_s = sigmaj-sigmai
            !
            !f_t = sqrt( (spinj-f_s*sigmaj )*( spinj + f_s*sigmaj+1.0_rk ) )*&
            !      sqrt( (jval -f_s*omegaj )*( jval  + f_s*omegaj+1.0_rk ) )
            !
            f_t = sqrt( spini*(spini+1.0_rk)-(sigmai+0.5_rk*f_s)*(sigmai    ) )*&
                  sqrt( spini*(spini+1.0_rk)-(sigmai+0.5_rk*f_s)*(sigmai+f_s) )
            !
            f_ss = field%matelem(ivib,jvib)*f_t*sc
            !
            hmat(i,j) = hmat(i,j) + f_ss
            !
            ! print out the internal matrix at the first grid point
            if (zDebug) then
              if (iverbose>=4.and.abs(hmat(i,j))>sqrt(small_)) then
                 !$omp critical
                 write(printout_,'("    SS-o",2i3)') ilevel,jlevel
                 printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                 if (abs(hmat(i,j))>sqrt(small_)) then
                   write(printout_,'(g12.4)') hmat(i,j)/sc
                   printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                 endif
                 !$omp end critical
              endif
            endif
            !
          endif
          !
        enddo
        !
        ! Non-diagonal spin-rotaion term
        !
        do isr = 1,Nsr
          !
          field => spinrot(isr)
          !
          ! Two options are possible:
          ! 1. <Sigma,Omega,Lambda|HSR|Sigma+/-1,Omega+/-1,Lambda>
          ! 2. <Sigma,Omega,Lambda|HSR|Sigma+/-1,Omega,Lambda-/+>
          !
          ! 1. <Sigma,Omega,Lambda|HSR|Sigma+/-1,Omega+/-1,Lambda>
          if (spinrot(isr)%istate==istate.and.spinrot(isr)%jstate==jstate.and.istate==jstate.and.&
              abs(nint(sigmaj-sigmai))==1.and.(ilambda==jlambda).and.nint(spini-spinj)==0) then
            !
            f_s = sigmaj-sigmai
            !
            f_t = sqrt( jval* (jval +1.0_rk)-omegai*(omegai+f_s) )*&
                  sqrt( spini*(spini+1.0_rk)-sigmai*(sigmai+f_s) )
            !
            f_sr = field%matelem(ivib,jvib)*f_t*sc
            !
            hmat(i,j) = hmat(i,j) + f_sr*0.5_rk
            !
            ! print out the internal matrix at the first grid point
            if (zDebug) then
              if (iverbose>=4.and.abs(hmat(i,j))>sqrt(small_)) then
                !$omp critical
                write(printout_,'("    SR",2i3)') ilevel,jlevel
                printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                if (abs(hmat(i,j))>sqrt(small_)) then
                  write(printout_,'(g12.4)') hmat(i,j)/sc
                  printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                endif
                !$omp end critical
              endif
            endif
            !
          endif
          !
          ! 2. <Sigma,Omega,Lambda|HSR|Sigma+/-1,Omega,Lambda-/+>
          ! with the effective parameter gamma_v including the matrix element <Lambda|L+/-|lambda-/+1>
          if (spinrot(isr)%istate==istate.and.spinrot(isr)%jstate==jstate.and.&
              abs(nint(sigmaj-sigmai))==1.and.abs(ilambda-jlambda)==1.and.nint(spini-spinj)==0) then
            !
            do ipermute  = 0,1
              !
              if (ipermute==0) then
                !
                istate_ = field%istate ; ilambda_ = field%lambda
                jstate_ = field%jstate ; jlambda_ = field%lambdaj
                !
              else  ! permute
                !
                jstate_ = field%istate ; jlambda_ = field%lambda
                istate_ = field%jstate ; ilambda_ = field%lambdaj
                !
              endif
              !
              ! however the permutation makes sense only when for non diagonal <State,Lambda,Spin|F|State',Lambda',Spin'>
              ! otherwise it will cause a double counting:
              !
              if (ipermute==1.and.istate_==jstate_.and.ilambda_==jlambda_) cycle
              !
              ! check if we at the right electronic states
              if( istate/=istate_.or.jstate/=jstate_ ) cycle
              !
              ! We should also take into account that Lambda can change sign (only Lambda>0 is given in input)
              ! In order to recover other combinations we apply the symmetry transformation
              ! laboratory fixed inversion which is equivalent to the sigmav operation
              !                    (sigmav= 0 correspond to the unitary transformation)
              do isigmav = 0,1
                !
                ! the permutation is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
                ! avoid the double counting.
                if( isigmav==1.and. abs( field%lambda ) + abs( field%lambdaj )==0 ) cycle

                ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
                ilambda_ = ilambda_*(-1)**isigmav
                jlambda_ = jlambda_*(-1)**isigmav
                !
                ! proceed only if the quantum numbers of the field equal to the corresponding <i| and |j> quantum numbers:
                if (ilambda_/=ilambda.or.jlambda_/=jlambda) cycle
                !
                !
                ! double check
                if (zDebug) then
                  if (spini/=poten(istate)%spini.or.spinj/=poten(jstate)%spini) then
                    write(out,'("SR: reconstructed spini ",f8.1," or spinj ",f8.1," do not agree with stored values ", &
                               & f8.1,1x,f8.1)') spini,spinj,poten(istate)%spini,poten(jstate)%spini
                    stop 'SR: wrongly reconsrtucted spini or spinj'
                  endif 
                endif
                !
                f_grid  = field%matelem(ivib,jvib)
                !
                ! <Lx> and <Ly> don't depend on Sigma
                !
                ! L*S part of the spin-rotation
                !
                ! the selection rules are Delta Sigma = - Delta Lambda (Delta Spin = 0)
                !
                ! factor to switch between <Sigma+1|S+|Sigma> and <Sigma-1|S-|Sigma>:
                f_s = real(ilambda-jlambda,rk)
                !
                ! the bra-component of Sigma (i.e. sigmaj):
                sigmaj_ = sigmai+f_s
                !
                ! make sure that this sigmaj_ is consistent with the current ket-sigmaj
                if (nint(2.0_rk*sigmaj_)==nint(2.0*sigmaj)) then
                  !
                  f_t = f_grid
                  !
                  ! the result of the symmetry transformation:
                  if (isigmav==1) then
                    !
                    ! we assume that
                    ! sigmav <Lamba|L+|Lambda'> => <-Lamba|L-|-Lambda'> == <Lamba|L+|Lambda'>(-1)^(Lamba+Lambda')
                    ! and <Lamba|L+|Lambda'> is an unique quantity given in the input
                    ! however we don't apply the sigmav transformation to sigma or omega
                    ! since we only need to know how <Lamba|L+/-|Lambda'> transforms in order to relate it to the
                    ! value given in input.
                    !
                    itau = 0
                    !
                    if (ilambda_==0.and.poten(istate)%parity%pm==-1) itau = itau+1
                    if (jlambda_==0.and.poten(jstate)%parity%pm==-1) itau = itau+1
                    !
                    f_t = f_t*(-1.0_rk)**(itau)
                    !
                  endif
                  !
                  ! the matrix element <Sigmai| S+/- |Sigmai+/-1>
                  !
                  f_t = sqrt( (spini-f_s*sigmai)*(spini+f_s*sigmai+1.0_rk) )*f_t
                  !
                  !f_t = sqrt( spini*(spini+1.0_rk)-sigmai*(sigmai+f_s)  )*f_t
                  !
                  hmat(i,j) = hmat(i,j) - f_t*0.5_rk
                  !
                  ! print out the internal matrix at the first grid point
                  if (zDebug) then
                    !$omp critical
                    if (iverbose>=4.and.abs(hmat(i,j))>sqrt(small_)) then
                      write(printout_,'(i3,"-SR",2i3)') isr,ilevel,jlevel
                      printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                      write(printout_,'(g12.4)') hmat(i,j)/sc
                      printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                    endif
                    !$omp end critical
                  endif
                  !
                endif
                !
              enddo
              !
            enddo
            !
          endif
          !
        enddo
        !
        ! J*S part (S-uncoupling)
        !
        ! The selection rules are Delta Spin=0, Delta Lambda = 0, Delta Sigma = +/- 1
        ! and (CHECK!!) istate==jstate (?)
        !
        if (abs(nint(sigmaj-sigmai))==1.and.ilambda==jlambda.and.nint(spini-spinj)==0.and.istate==jstate) then
          !
          !if (nint(sigmai-sigmaj)/=nint(omegai-omegaj)) cycle
          !
          f_s = sigmaj-sigmai
          !
          !f_t = sqrt( (spinj-f_s*sigmaj )*( spinj + f_s*sigmaj+1.0_rk ) )*&
          !      sqrt( (jval -f_s*omegaj )*( jval  + f_s*omegaj+1.0_rk ) )
          !
          f_t = sqrt( spini*(spini+1.0_rk)-sigmai*(sigmai+f_s) )*&  !== sqrt( ... sigmai*sigmaj)
                sqrt( jval* (jval +1.0_rk)-omegai*(omegai+f_s) )    !== sqrt( ... omegai*omegaj)
          !
          if( job%zExclude_JS_coupling .eqv. .true.)  f_t = 0.0_rk ! do not include J.S coupling if flag is set
          !
          hmat(i,j) = hmat(i,j) - f_t*f_rot
          !
          !hmat(j,i) = hmat(i,j)
          !
          if (zDebug) then 
            if ( nint(omegai-omegaj)/=nint(sigmai-sigmaj) ) then
              write(out,'("J*S: omegai-omegaj/=sigmai-sigmaj ",2f8.1,2x,2f8.1," for i,j=",2(i0,2x))') omegai,omegaj, &
                sigmai,sigmaj,i,j
              stop 'J*S: omegai/=omegaj+/-1 '
            endif
          endif
          !
          ! print out the internal matrix at the first grid point
          if (zDebug) then
            if (iverbose>=4.and.abs(hmat(i,j))>sqrt(small_)) then
              !$omp critical
              write(printout_,'("  J-S(",2i3,")=")') ilevel,jlevel
              printout(ilevel) = trim(printout(ilevel))//trim(printout_)
              if (abs(hmat(i,j))>sqrt(small_)) then
                write(printout_,'(F12.4, A)') hmat(i,j)/sc, " ;"
                printout(ilevel) = trim(printout(ilevel))//trim(printout_)
              endif
              !$omp end critical
            endif
          endif
          !
        endif
        !
        ! spin-orbit part:
        loop_iso : do iso =1,Nspinorbits
          !
          field => spinorbit(iso)
          if (.not.((istate==field%istate.and.jstate==field%jstate).or.&
                    (istate==field%jstate.and.jstate==field%istate))) cycle
          !
          ! The selection rules are (Lefebvre-Brion and Field, Eq. (3.4.6)):
          ! Delta J = 0 ; Delta Omega  = 0 ; g<-/->u; e<->f; Sigma+<->Sigma-;
          ! Delta S = 0 or Delta S = 1 ; Delta Lambda = Delta Sigma = 0 or Delta Lambda = - Delta Sigma = +/- 1
          !
          if (nint(omegai-omegaj)/=0.or.nint(spini-spinj)>1 ) cycle
          if ( ilambda==0.and.jlambda==0.and.poten(istate)%parity%pm==poten(jstate)%parity%pm ) cycle
          if ( poten(istate)%parity%gu/=0.and.poten(istate)%parity%gu/=poten(jstate)%parity%gu ) cycle
          !
          do ipermute  = 0,1
            !
            if (ipermute==0) then
              !
              istate_ = field%istate ; ilambda_we = field%lambda  ; sigmai_we = field%sigmai ; spini_ = field%spini
              jstate_ = field%jstate ; jlambda_we = field%lambdaj ; sigmaj_we = field%sigmaj ; spinj_ = field%spinj
              !
            else  ! permute
              !
              jstate_ = field%istate ; jlambda_we = field%lambda  ; sigmaj_we = field%sigmai ; spinj_ = field%spini
              istate_ = field%jstate ; ilambda_we = field%lambdaj ; sigmai_we = field%sigmaj ; spini_ = field%spinj
              !
            endif
            ! proceed only if the spins of the field equal the corresponding <i| and |j> spins of the current matrix elements.
            ! otherwise skip it:
            if ( nint(spini_-spini)/=0.or.nint(spinj_-spinj)/=0 ) cycle
            !
            ! however the permutation makes sense only when for non diagonal <State,Lambda,Spin|F|State',Lambda',Spin'>
            ! otherwise it will cause a double counting:
            !
            if (ipermute==1.and.istate_==jstate_.and.ilambda_we==jlambda_we.and.nint(sigmai_we-sigmaj_we)==0.and. &
                nint(spini_-spinj_)==0) cycle
            !
            ! check if we at the right electronic states
            if( istate/=istate_.or.jstate/=jstate_ ) cycle
            !
            ! We apply the Wigner-Eckart theorem to reconstruct all combinations of <Lamba Sigma |HSO|Lamba Sigma' >
            ! connected with the reference (input) <Lamba Sigma_r |HSO|Lamba Sigma_r' > by this theorem.
            ! Basically, we loop over Sigma (Sigma = -S..S).  The following 3j-symbol for the reference states will
            ! be conidered:
            ! / Si      k  Sj     \    k  = 1
            ! \ -Sigmai q  Sigmaj /    q  = Sigmai - Sigmaj
            !
            ! reference q from Wigner-Eckart
            q_we = sigmai_we-sigmaj_we
            !
            ! We should consider also a permutation <State',Lambda',Spin'|F|State,Lambda,Spin> if this makes a change.
            ! This could be imortant providing that we constrain the i,j indexes to be i<=j (or i>=j).
            ! We also assume that the matrix elements are real!
            !
            ! First of all we can check if the input values are not unphysical and consistent with Wigner-Eckart:
            ! the corresponding three_j should be non-zero:
            three_j_ref = three_j(spini_, 1.0_rk, spinj_, -sigmai_we, q_we, sigmaj_we)
            !
            imulti = nint(spini_ +1.0_rk - sigmai_we)
            !
            !three_j_ref = threej(int(spini_),1,int(spinj_),imulti,nint(q_we))
            !
            !if ( abs( three_j_ref-three_j_ )>sqrt(small_) ) then
            !   write(out,"('Error three_j_ref',2f18.8,'  ',5f12.1)") three_j_ref,three_j_,spini_,spinj_,sigmai_we,q_we,sigmaj_we
            !endif
            !
            if (zDebug) then
              if (abs(three_j_ref)<small_) then
                write(out,"('The Spin-orbit field ',2i3,' is incorrect according to Wigner-Eckart, three_j = 0 ')") &
                  field%istate,field%jstate
                write(out,"('Check S_i, S_j, Sigma_i, Sigma_j =  ',4f9.2)") spini_,spinj_,sigmai_we,sigmaj_we
                stop "The S_i, S_j, Sigma_i, Sigma_j are inconsistent"
              endif
              !
            end if
            !
            ! Also check the that the SO is consistent with the selection rules for SO
            !
            if (zDebug) then
              if ((ilambda_we-jlambda_we+nint(sigmai_we-sigmaj_we) /= 0 &
                  .or. nint(spini_-spinj_) > 1 &
                  .or. ( &
                    ilambda_we==0 &
                    .and. jlambda_we==0 &
                    .and. poten(field%istate)%parity%pm == poten(field%jstate)%parity%pm &
                  ) &
                  .or. (ilambda_we-jlambda_we) /= -nint(sigmai_we-sigmaj_we) &
                  .or. abs(ilambda_we-jlambda_we) > 1 &
                  .or. abs(nint(sigmai_we-sigmaj_we)) > 1 &
                  .or. ( &
                    poten(field%istate)%parity%gu /= 0 &
                    .and. poten(field%istate)%parity%gu /= poten(field%jstate)%parity%gu &
                  ) ) ) then
                !
                write(out,"('The quantum numbers of the spin-orbit field ',2i3,' are inconsistent" // &
                      " with SO selection rules: ')") field%istate,field%jstate
                write(out,"('Delta J = 0 ; Delta Omega  = 0 ; g<-/->u; e<-/->f; Sigma+<->Sigma-; " // &
                      "Delta S = 0 or Delta S = 1 ; Delta Lambda = Delta Sigma = 0 or Delta Lambda = - Delta Sigma = +/- 1')")
                write(out,"('Check S_i, S_j, Sigma_i, Sigma_j, lambdai, lambdaj =  ',4f9.2,2i4)") &
                  spini_,spinj_,sigmai_we,sigmaj_we,ilambda_we,jlambda_we
                stop "The S_i, S_j, Sigma_i, Sigma_j lambdai, lambdaj are inconsistent with selection rules"
              endif
              !
            endif
            !
            do isigma2 = -nint(2.0*spini_),nint(2.0*spini_),2
              !
              ! Sigmas from Wigner-Eckart
              sigmai_ = real(isigma2,rk)*0.5_rk
              sigmaj_ = sigmai_ - q_we
              !
              ! three_j for current Sigmas
              three_j_ = three_j(spini_, 1.0_rk, spinj_, -sigmai_, q_we, sigmaj_)
              !
              if (abs(sigmaj_)>spinj_) cycle
              !
              !imulti = nint(spini_ +1.0_rk - sigmai_)
              !
              !three_j_ = threej(int(spini_),1,int(spinj_),imulti,nint(q_we))
              !
              !if ( abs( three_j_-three_j__ )>sqrt(small_) ) then
              !   write(out,"('Error three_j_ref',2f18.8,'  ',5f12.1)") three_j_,three_j__,spini_,spinj_,sigmai_we,q_we,sigmaj_we
              !endif
              !
              ! current value of the SO-matrix element from Wigner-Eckart
              SO = (-1.0_rk)**(sigmai_-sigmai_we)*three_j_/three_j_ref*field%matelem(ivib,jvib)
              !
              ! We should also take into account that Lambda and Sigma can change sign
              ! since in the input we give only a unique combination of matrix elements, for example
              ! < 0 0 |  1  1 > is given, but < 0 0 | -1 -1 > is not, assuming that the program will generate the missing
              ! combinations.
              !
              ! In order to recover other combinations we apply the symmetry transformation
              ! laboratory fixed inversion which is equivalent to the sigmav operation
              !                    (sigmav= 0 correspond to the unitary transformation)
              do isigmav = 0,1
                !
                ! sigmav is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
                ! avoid the double counting.
                if( isigmav==1.and.nint( abs( 2.0*sigmai_ )+ abs( 2.0*sigmaj_ ) )+abs( ilambda_we )+abs( jlambda_we )==0 ) &
                  cycle
                !
                ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
                ilambda_ = ilambda_we*(-1)**isigmav
                jlambda_ = jlambda_we*(-1)**isigmav
                sigmai_ = sigmai_*(-1.0_rk)**isigmav
                sigmaj_ = sigmaj_*(-1.0_rk)**isigmav
                !
                omegai_ = sigmai_+real(ilambda_)
                omegaj_ = sigmaj_+real(jlambda_)
                !
                ! Check So selection rules
                if ( ( ilambda_-jlambda_)/=-nint(sigmai_-sigmaj_).or.abs(sigmai_-sigmaj_)>1.or.omegai_/=omegaj_ ) cycle
                !
                ! proceed only if the quantum numbers of the field equal
                ! to the corresponding <i| and |j> quantum numbers of the basis set. otherwise skip it:
                if ( nint(sigmai_-sigmai)/=0.or.nint(sigmaj_-sigmaj)/=0.or.ilambda_/=ilambda.or.jlambda_/=jlambda ) cycle
                !
                f_t = SO*sc
                !
                ! the result of the symmetry transformtaion applied to the <Lambda,Sigma|HSO|Lambda',Sigma'> only
                if (isigmav==1) then
                  !
                  ! still not everything is clear here: CHECK!
                  !
                  itau = -ilambda_-jlambda_ +nint(spini_-sigmai_)+nint(spinj_-sigmaj_) !+nint(jval-omegai)+(jval-omegaj)
                  !
                  !itau = nint(spini_-sigmai_)+nint(spinj_-sigmaj_) ! +nint(jval-omegai)+(jval-omegaj)
                  !
                  !itau = 0
                  !
                  if (ilambda_==0.and.poten(istate)%parity%pm==-1) itau = itau+1
                  if (jlambda_==0.and.poten(jstate)%parity%pm==-1) itau = itau+1
                  !
                  f_t = f_t*(-1.0_rk)**(itau)
                  !
                endif
                !
                ! double check
                if ( zDebug ) then
                  if (nint(omegai-omegai_)/=0 .or. nint(omegaj-omegaj_)/=0 ) then
                    write(out,'(A,f8.1," or omegaj ",f8.1," do not agree with stored values ",f8.1,1x,f8.1)') &
                      "SO: reconsrtucted omegai", omegai_,omegaj_,omegai,omegaj
                    stop 'SO: wrongly reconsrtucted omegai or omegaj'
                  endif
                endif
                !
                ! we might end up in eilther parts of the matrix (upper or lower),
                ! so it is safer to be general here and
                ! don't restrict to lower part as we have done above
                !
                hmat(i,j) = hmat(i,j) + f_t
                !
                !hmat(j,i) = hmat(i,j)
                !
                ! print out the internal matrix at the first grid point
                if (zDebug) then
                  if (iverbose>=4.and.abs(hmat(i,j))>small_) then
                    !$omp critical
                    write(printout_,'(i3,"-SO",2i3)') iso,ilevel,jlevel
                    printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                    write(printout_,'(g12.4)') f_t/sc
                    printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                    !$omp end critical
                  endif 
                  !
                endif
                !
                cycle loop_iso
                !
              enddo
            enddo
          enddo
        enddo  loop_iso
        !
        !
        ! L*S and J*L parts
        !
        loop_ilxly : do ilxly =1,Nlxly
          !
          field => lxly(ilxly)
          !
          ! Also check that L+ is consistent with the selection rules
          !
          if ( zDebug) then 
            if (field%istate==field%jstate .or.abs(field%lambda-field%lambdaj)/=1 ) then
              write(out,"('The quantum numbers of the L+/Lx field ',2i3,' are inconsistent" // &
                    " with L+selection rules: ')") field%istate,field%jstate
              write(out,"('Delta Lamda = +/-1')")
              stop "Lx/L+ input is inconsistent with selection rules"
            endif
          endif
          !
          if (.not.((istate==field%istate.and.jstate==field%jstate).or.&
                    (istate==field%jstate.and.jstate==field%istate))) cycle
          !
          ! the field entry in the input gives only one combination of the quantum numbers for
          ! the matrix element <State,Lambda,Spin|F|State',Lambda',Spin'>
          ! LxLy  4 6 ;  lambda  0 1 ; spin   1.0 1.0
          ! we should consider also a permutation <State',Lambda',Spin'|F|State,Lambda,Spin> if this makes a change.
          ! This could be imortant providing that we constrain the i,j indexes to be i<=j (or i>=j)
          ! We also assume that the matrix elements are real!
          !
          do ipermute  = 0,1
            !
            if (ipermute==0) then
              !
              istate_ = field%istate ; ilambda_ = field%lambda  ; spini_ = field%spini
              jstate_ = field%jstate ; jlambda_ = field%lambdaj ; spinj_ = field%spinj
              !
            else  ! permute
              !
              jstate_ = field%istate ; jlambda_ = field%lambda  ; spinj_ = field%spini
              istate_ = field%jstate ; ilambda_ = field%lambdaj ; spini_ = field%spinj
              !
            endif
            !
            ! however the permutation makes sense only when for non diagonal <State,Lambda,Spin|F|State',Lambda',Spin'>
            ! otherwise it will cause a double counting:
            !
            if (ipermute==1.and.istate_==jstate_.and.ilambda_==jlambda_.and.nint(spini_-spinj_)==0) cycle
            !
            ! check if we at the right electronic states
            if( istate/=istate_.or.jstate/=jstate_ ) cycle
            !
            ! We should also take into account that Lambda can change sign (only Lambda>0 is given in input)
            ! In order to recover other combinations we apply the symmetry transformation
            ! laboratory fixed inversion which is equivalent to the sigmav operation
            !                    (sigmav= 0 correspond to the unitary transformation)
            do isigmav = 0,1
              !
              ! the permutation is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
              ! avoid the double counting.
              if( isigmav==1.and. abs( field%lambda ) + abs( field%lambdaj )==0 ) cycle

              ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
              ilambda_ = ilambda_*(-1)**isigmav
              jlambda_ = jlambda_*(-1)**isigmav
              !
              ! proceed only if the quantum numbers of the field equal to the corresponding <i| and |j> quantum numbers:
              if (istate/=istate_.or.jstate_/=jstate.or.ilambda_/=ilambda.or.jlambda_/=jlambda) cycle
              !
              ! check the selection rule Delta Lambda = +/1
              if (abs(ilambda-jlambda)/=1) cycle
              !
              ! double check
              if (zDebug) then 
                if (spini/=poten(istate)%spini.or.spinj/=poten(jstate)%spini) then
                  write(out,'("LJ: reconstructed spini ",f8.1," or spinj ",f8.1," do not agree with stored values ", &
                             & f8.1,1x,f8.1)') spini,spinj,poten(istate)%spini,poten(jstate)%spini
                  stop 'LJ: wrongly reconsrtucted spini or spinj'
                endif
              endif
              !
              f_grid  = field%matelem(ivib,jvib)
              !
              ! <Lx> and <Ly> don't depend on Sigma
              !
              ! L*S part (spin-electronic coupling)
              !
              ! the selection rules are Delta Sigma = - Delta Lambda (Delta Spin = 0)
              !
              ! factor to switch between <Sigma+1|S+|Sigma> and <Sigma-1|S-|Sigma>:
              f_s = real(ilambda-jlambda,rk)
              !
              ! the bra-component of Sigma (i.e. sigmaj):
              sigmaj_ = sigmai+f_s
              !
              ! make sure that this sigmaj_ is consistent with the current ket-sigmaj
              if (nint(2.0_rk*sigmaj_)==nint(2.0*sigmaj)) then
                !
                f_t = f_grid
                !
                ! the result of the symmetry transformation:
                if (isigmav==1) then
                  !
                  ! we assume that
                  ! sigmav <Lamba|L+|Lambda'> => <-Lamba|L-|-Lambda'> == <Lamba|L+|Lambda'>(-1)^(Lamba+Lambda')
                  ! and <Lamba|L+|Lambda'> is an unique quantity given in the input
                  ! however we don't apply the sigmav transformation to sigma or omega
                  ! since we only need to know how <Lamba|L+/-|Lambda'> transforms in order to relate it to the
                  ! value given in input.
                  !
                  !itau = ilambda-jlambda+nint(spini-sigmai)+nint(spinj-sigmaj)!-nint(omegai+omegaj)
                  !
                  ! we try to remove also lambda from the sigmav transformation!!
                  !
                  itau = 0 !!!! ilambda-jlambda
                  !
                  !itau = ilambda-jlambda
                  !
                  if (ilambda_==0.and.poten(istate)%parity%pm==-1) itau = itau+1
                  if (jlambda_==0.and.poten(jstate)%parity%pm==-1) itau = itau+1
                  !
                  f_t = f_t*(-1.0_rk)**(itau)
                  !
                  ! change the sign of <|L+|> to get sigmav*<|L+|>=-<|L-|> if necessary
                    !! f_t = sign(1.0_rk,f_s)*f_t
                  !
                endif
                !
                ! the matrix element <Sigmai| S+/- |Sigmai+/-1>
                !
                f_t = sqrt( (spini-f_s*sigmai)*(spini+f_s*sigmai+1.0_rk) )*f_t
                !
                !f_t = sqrt( spini*(spini+1.0_rk)-sigmai*(sigmai+f_s)  )*f_t
                !
                hmat(i,j) = hmat(i,j) + f_t
                !hmat(j,i) = hmat(i,j)
                !
                ! print out the internal matrix at the first grid point
                if (zDebug) then 
                  if (iverbose>=4.and.abs(hmat(i,j))>sqrt(small_)) then
                     !$omp critical
                     write(printout_,'(i3,"-LS",2i3)') ilxly,ilevel,jlevel
                     printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                     write(printout_,'(g12.4)') hmat(i,j)/sc
                     printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                     !$omp end critical
                  endif
                endif
                !
              endif
              !
              ! L*J part (L-uncoupling)
              !
              ! The selection rule is simple: Delta Sigma = 0, Delta Spin = 0,
              ! i.e. bra and ket sigma are equal:
              !
              if (nint(2.0_rk*sigmai)==nint(2.0*sigmaj)) then
                !
                ! however omega should change by 1 (via J+/-) exactly as lambda changes (with L-/+):
                ! (f_l will be needed to switch between J+ and J-)
                f_l = real(jlambda-ilambda,rk)
                !
                ! we should obtain  omegaj = omega+f_l
                ! double check
                if ( zDebug) then
                  if (nint( 2.0_rk*omegaj )/=nint( 2.0_rk*(omegai+f_l) ) ) then
                    write(out,'("L*J omegaj ",f8.1," does agree with assumed ",f8.1," value omegai+/-1")') omegaj,omegai+f_l
                    stop 'wrongly reconsrtucted omegaj'
                  endif
                endif
                !
                f_t = f_grid
                !
                ! the result of the symmetry transformation sigmav:
                !
                if (isigmav==1) then
                  !
                  ! we assume that
                  ! sigmav <Lamba|L+|Lambda'> => <-Lamba|L-|-Lambda'> == <Lamba|L+|Lambda'>(-1)^(Lamba+Lambda')
                  ! and <Lamba|L+|Lambda'> is an unique quantity given in the input
                  ! (see alos above)
                  !
                  !itau = ilambda-jlambda+nint(spini-sigmai)+nint(spinj-sigmaj)-nint(omegai+omegaj)
                  !
                  ! we try now removing lambda from sigmav transormation!!!
                  !
                  itau = 0 !! ilambda-jlambda
                  !
                  !itau = ilambda-jlambda
                  !
                  if (ilambda==0.and.poten(istate)%parity%pm==-1) itau = itau+1
                  if (jlambda==0.and.poten(jstate)%parity%pm==-1) itau = itau+1
                  !
                  f_t = f_t*(-1.0_rk)**(itau)
                  !
                endif
                !
                ! For <Omega|<Lambda|L+ J- |Lambda+1>|Omega+1> f_l = 1
                ! For <Omega|<Lambda|L- J+ |Lambda-1>|Omega-1> f_l =-1
                !
                f_t = sqrt( (jval-f_l*omegai)*(jval+f_l*omegai+1.0_rk) )*f_t
                !
                !f_t = sqrt( jval*(jval+1.0_rk)-omegai*(omega+f_l) )*f_t
                !
                hmat(i,j) = hmat(i,j) - f_t
                !hmat(j,i) = hmat(i,j)
                !
                ! print out the internal matrix at the first grid point
                if (zDebug) then 
                  if (iverbose>=4.and.abs(hmat(i,j))>small_) then
                    !$omp critical
                    write(printout_,'(i3,"-LJ",2i3)') ilxly,ilevel,jlevel
                    printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                    write(printout_,'(g12.4)') hmat(i,j)/sc
                    printout(ilevel) = trim(printout(ilevel))//trim(printout_)
                    !$omp end critical
                  endif
                endif
                !
              endif
              !
            enddo
            !
          enddo
          !
        enddo loop_ilxly
        !
        !
        ! Non-diagonal lambda-doubling terms (Brown & Merer 1979 for Pi; Brown, Cheung & Merer 1987 for Delta/general |Lambda|)
        !
        if (istate==jstate.and.ilambda/=0.and.ilambda==-jlambda.and.nint(spini-spinj)==0) then
          two_L = 2*abs(ilambda)
          n_S = abs(nint(sigmaj-sigmai))
          n_J = abs(nint(omegai-omegaj))
          if (n_S+n_J==two_L.and.(ilambda-jlambda)==nint(sigmaj-sigmai)+nint(omegai-omegaj)) then
            s_sq = spini*(spini+1.0_rk)
            f_s = 1.0_rk
            if (n_S>0) then
              f_s1 = sign(1.0_rk,sigmai-sigmaj)
              do m_ld = 0,n_S-1
                f_s = f_s*sqrt(max(0.0_rk,s_sq-(sigmaj+real(m_ld,rk)*f_s1)*(sigmaj+real(m_ld+1,rk)*f_s1)))
              enddo
            endif
            f_j = 1.0_rk
            if (n_J>0) then
              f_o1 = sign(1.0_rk,omegaj-omegai)
              do m_ld = 0,n_J-1
                f_j = f_j*sqrt(max(0.0_rk,jval_sq-(omegaj-real(m_ld,rk)*f_o1)*(omegaj-real(m_ld+1,rk)*f_o1)))
              enddo
            endif
            select case (n_S)
            case (4)
              do ild = 1,Nlambdam
                if (lambdam(ild)%istate==istate.and.lambdam(ild)%jstate==jstate) then
                  field => lambdam(ild)
                  f_lo = field%matelem(ivib,jvib)*f_s*f_j*sc
                  hmat(i,j) = hmat(i,j) + f_lo*0.5_rk
                endif
              enddo
            case (3)
              do ild = 1,Nlambdan
                if (lambdan(ild)%istate==istate.and.lambdan(ild)%jstate==jstate) then
                  field => lambdan(ild)
                  f_lo = field%matelem(ivib,jvib)*f_s*f_j*sc
                  hmat(i,j) = hmat(i,j) - f_lo*0.5_rk
                endif
              enddo
            case (2)
              do ild = 1,Nlambdaopq
                if (lambdaopq(ild)%istate==istate.and.lambdaopq(ild)%jstate==jstate) then
                  field => lambdaopq(ild)
                  f_lo = field%matelem(ivib,jvib)*f_s*f_j*sc
                  hmat(i,j) = hmat(i,j) + f_lo*0.5_rk
                endif
              enddo
            case (1)
              do ild = 1,Nlambdap2q
                if (lambdap2q(ild)%istate==istate.and.lambdap2q(ild)%jstate==jstate) then
                  field => lambdap2q(ild)
                  f_lo = field%matelem(ivib,jvib)*f_s*f_j*sc
                  hmat(i,j) = hmat(i,j) - f_lo*0.5_rk
                endif
              enddo
            case (0)
              do ild = 1,Nlambdaq
                if (lambdaq(ild)%istate==istate.and.lambdaq(ild)%jstate==jstate) then
                  field => lambdaq(ild)
                  f_lo = field%matelem(ivib,jvib)*f_s*f_j*sc
                  hmat(i,j) = hmat(i,j) + f_lo*0.5_rk
                endif
              enddo
            end select
          endif
        endif
        !
      enddo  ! j
    enddo  ! i
    !$omp end parallel do
    !
    if (iverbose>=3) write(out,'("...done!")')
    !
    if (zDebug) then 
      if (iverbose>=4) then
         ! print out the structure of the submatrix
         !
         write(out,'(/"Non-zero matrix elements of the coupled Sigma-Lambda matrix:")')
         write(out, '(A, ES10.2,A)') 'Threshold for printing is ', small_, ' cm^-1'
         write(out,'(A)') 'RV == Rotational-vibrational'
         write(out,'(A)') 'SO == Spin-Orbit interaction'
         write(out,'(A)') 'SS == Spin-Spin interaction'
         write(out,'(A)') 'JS == J.S interaction (aka S-uncoupling)'
         write(out,'(A)') 'LS == L.J interaction (aka L-uncoupling)'
         write(out,'(A)') 'LS == L.S interaction (spin-electronic)'
         !
         do ilevel = 1,Nlambdasigmas
           write(out,'(a)') trim( printout(ilevel) )
         enddo
         !
         write(out,'(" "/)')
      endif
      !
    endif
    !
    if (iverbose>=4) call TimerStop('Construct the hamiltonian')
    !
    deallocate(printout)
    !
  end subroutine Compute_rovibronic_Hamiltonian_in_lambda_sigma_representation


subroutine Compute_rovibron_Hamiltonian_lambda_S_repres_opt(iverbose,jval,ngrid,Ntotal,Nlambdasigmas,&
                                                            sc,icontr,contrenergy,Nspin_max,multi_max,threej,hmat)
    !
    ! Optimized version with reduced redundancy and improved performance
    !
    implicit none
    !
    integer(ik),intent(in)   :: iverbose,ngrid,Ntotal,Nlambdasigmas,Nspin_max,multi_max
    real(rk),intent(in)      :: sc,jval
    type(quantaT),intent(in) :: icontr(Ntotal)
    real(rk),intent(in)      :: contrenergy(ngrid*Nestates)
    real(rk),intent(in)      :: threej(0:Nspin_max,2,0:Nspin_max,1:multi_max,-2:2)
    real(rk),intent(out)     :: hmat(Ntotal,Ntotal)
    !    
    integer(ik) :: i,ivib,ilevel,istate,imulti,ilambda,v_i,j,jvib,jlevel,jstate,jmulti,jlambda,v_j
    integer(ik) :: ibobrot,isr,iL2,idiab,iNAC,iss,isso,ilxly,ild,istate_,jstate_,ilambda_we,jlambda_we,iso,&
                   ilambda_,jlambda_,itau,isigma2,isigmav,ipermute,ibobvib
    integer(ik) :: alloc
    real(rk)    :: omegai,sigmai,spini,sigmaj,omegaj,spinj,f_nac
    real(rk)    :: erot,f_rot,f_bobrot,f_ss,f_sr,f_l2,f_diabatic,q_we,three_j_ref,three_j_,SO,f_s,f_t,f_grid,f_s2,f_s1,f_lo,&
                   sigmai_,sigmaj_,sigmai_we,sigmaj_we,spinj_,spini_,omegai_,omegaj_,f_o2,f_o1,f_l,three_j__,f_bobvib
    logical     :: is_diagonal, use_debug_print, skip_numerov
    !
    character(len=250),allocatable :: printout(:)
    character(cl)         :: printout_
    type(fieldT),pointer  :: field

    ! Precompute commonly used values
    real(rk) :: jval_factor, jval_sq
    logical :: exclude_JS
    
    !    
    allocate(printout(Nlambdasigmas),stat=alloc)
    if (alloc/=0) stop 'cannot allocate printout'
    printout = ''
    !
    if (iverbose>=4) call MemoryReport
    !
    hmat = 0
    !
    if (iverbose>=4) call TimerStart('Construct the hamiltonian')
    !
    if (iverbose>=3) write(out,'(/"Construct the hamiltonian matrix")')
    !
    ! Precompute constants
    jval_sq = jval * (jval + 1.0_rk)
    exclude_JS = job%zExclude_JS_coupling
    use_debug_print = zDebug .and. (iverbose >= 4)
    
    !$omp parallel do private(i,ivib,ilevel,istate,sigmai,imulti,ilambda,omegai,spini,v_i,j,jvib,jlevel,jstate,sigmaj,jmulti,&
    !$omp & jlambda,omegaj,spinj,v_j,f_rot,ibobrot,field,f_bobrot,erot,iss,f_ss,isr,f_sr,ibobvib,f_bobvib,iL2,f_l2,idiab,&
    !$omp & ipermute,istate_,jstate_,f_diabatic,iNAC,f_nac,q_we,three_j_ref,ilambda_we,spini_,spinj_,sigmai_we,sigmaj_we,&
    !$omp & jlambda_we,isigma2,sigmai_,sigmaj_,three_j_,SO,ilambda_,jlambda_,omegai_,omegaj_,itau,isso,&
    !$omp & f_s,f_t,isigmav,f_grid,iso,ilxly,f_l,ild,f_s2,f_s1,f_lo,f_o2,f_o1,printout_,is_diagonal,skip_numerov) &
    !$omp shared(hmat,exclude_JS,jval_sq,use_debug_print) schedule(guided)    
    do i = 1,Ntotal
      !
      ! Extract quantum numbers for state i
      ivib = icontr(i)%ivib
      ilevel = icontr(i)%ilevel
      istate = icontr(i)%istate
      sigmai = icontr(i)%sigma
      imulti = icontr(i)%imulti
      ilambda = icontr(i)%ilambda
      omegai = icontr(i)%omega
      spini = icontr(i)%spin
      v_i = icontr(i)%v
      !
      ! Diagonal contribution from contracted vibrational solution
      hmat(i,i) = contrenergy(ivib)
      !
      skip_numerov = (trim(poten(istate)%integration_method) == "NUMEROV")
      if (skip_numerov) cycle
      !
      do j = i,Ntotal
        !
        ! Extract quantum numbers for state j
        jvib = icontr(j)%ivib
        jlevel = icontr(j)%ilevel
        jstate = icontr(j)%istate
        sigmaj = icontr(j)%sigma
        jmulti = icontr(j)%imulti
        jlambda = icontr(j)%ilambda
        omegaj = icontr(j)%omega
        spinj = icontr(j)%spin
        v_j = icontr(j)%v
        !
        is_diagonal = (ilevel == jlevel)
        !
        if (iverbose>=6) write(out,'("ilevel,ivib = ",2(i0,2x))') ilevel,ivib
        !
        ! Centrifugal factor (needed for multiple terms)
        f_rot = brot(1)%matelem(ivib,jvib)
        !
        ! BOB centrifugal (rotational) correction
        call add_bobrot_correction(ibobrot, istate, jstate, ivib, jvib, f_rot)
        !
        ! ===== DIAGONAL ELEMENTS =====
        if (is_diagonal) then
          ! Rotational energy
          erot = f_rot * (jval_sq - omegai**2 - job%diag_L2_fact*real(ilambda**2,rk) + &
                         spini*(spini+1.0_rk) - sigmai**2)
          hmat(i,j) = hmat(i,j) + erot
          
          if (use_debug_print .and. abs(hmat(i,j)) > small_) then
            !$omp critical
            write(printout(ilevel),'(A,F15.3,A)') "RV=", hmat(i,j)/sc, "; "
            !$omp end critical
          endif
          !
          ! Diagonal spin-spin term
          call add_diagonal_spinspin(iss, istate, ivib, jvib, spini, sigmai, hmat(i,j), ilevel, printout)
          !
          ! Diagonal spin-rotation term
          call add_diagonal_spinrot(isr, istate, ivib, jvib, spini, sigmai, hmat(i,j))
          !
          ! Higher-order diagonal spin-orbit (eta) and spin-spin (theta) terms (Brown et al. 1987 Eq. 16)
          call add_diagonal_so_eta_ss_theta(istate, ilambda, ivib, jvib, spini, sigmai, hmat(i,j))
          !
          ! BOB vibrational (alpha) term
          call add_bobvib_correction(ibobvib, istate, ivib, jvib, hmat(i,j), ilevel, printout, use_debug_print)
          !
        endif ! is_diagonal
        !
        ! ===== NON-DIAGONAL ELEMENTS =====
        !
        ! Non-diagonal L2 term
        if (istate /= jstate) then
          call add_L2_coupling(iL2, istate, jstate, ivib, jvib, f_rot, hmat(i,j))
        endif
        !
        ! Diabatic coupling
        if (ilambda == jlambda .and. nint(spini-spinj) == 0 .and. nint(sigmai-sigmaj) == 0) then
          call add_diabatic_coupling(idiab, istate, jstate, ivib, jvib, hmat(i,j), ilevel, jlevel, printout, use_debug_print)
        endif
        !
        ! NAC (Non-adiabatic coupling)
        if (ilambda == jlambda .and. nint(spini-spinj) == 0 .and. nint(sigmai-sigmaj) == 0) then
          call add_nac_coupling(iNAC, istate, jstate, ivib, jvib, hmat(i,j), ilevel, jlevel, printout, use_debug_print)
        endif
        !
        ! Non-diagonal spin-spin term
        if (nint(omegai-omegaj) == 0 .and. nint(spini-spinj) <= 2) then
          call add_offdiag_spinspin(iss, istate, jstate, ilambda, jlambda, spini, spinj, sigmai, sigmaj, &
                                    omegai, omegaj, ivib, jvib, hmat(i,j), ilevel, jlevel, printout, use_debug_print)
        endif
        !
        ! Spin-spin-o term
        call add_spinspino_coupling(isso, istate, jstate, ilambda, jlambda, spini, sigmai, sigmaj, &
                                    ivib, jvib, hmat(i,j), ilevel, jlevel, printout, use_debug_print)
        !
        ! Non-diagonal spin-rotation terms
        call add_offdiag_spinrot(isr, istate, jstate, ilambda, jlambda, spini, spinj, sigmai, sigmaj, &
                                omegai, omegaj, jval_sq, ivib, jvib, hmat(i,j), ilevel, jlevel, printout, use_debug_print)
        !
        ! J*S part (S-uncoupling)
        if (abs(nint(sigmaj-sigmai)) == 1 .and. ilambda == jlambda .and. &
            nint(spini-spinj) == 0 .and. istate == jstate) then
          call add_JS_coupling(spini, sigmai, sigmaj, omegai, omegaj, jval_sq, f_rot, exclude_JS, &
                              hmat(i,j), ilevel, jlevel, printout, use_debug_print)
        endif
        !
        ! Spin-orbit coupling
        if (nint(omegai-omegaj) == 0 .and. nint(spini-spinj) <= 1) then
          if (.not. (ilambda == 0 .and. jlambda == 0 .and. poten(istate)%parity%pm == poten(jstate)%parity%pm)) then
            if (poten(istate)%parity%gu == 0 .or. poten(istate)%parity%gu == poten(jstate)%parity%gu) then
              call add_spinorbit_coupling(iso, istate, jstate, ilambda, jlambda, spini, spinj, sigmai, sigmaj, &
                                         omegai, omegaj, ivib, jvib, hmat(i,j), ilevel, jlevel, printout, use_debug_print)
            endif
          endif
        endif
        !
        ! L*S and J*L parts (Lx-Ly coupling)
        call add_lxly_coupling(ilxly, istate, jstate, ilambda, jlambda, spini, spinj, sigmai, sigmaj, &
                              omegai, omegaj, jval_sq, ivib, jvib, hmat(i,j), ilevel, jlevel, printout, use_debug_print)
        !
        ! Lambda-doubling terms
        call add_lambda_doubling(ild, istate, jstate, ilambda, jlambda, spini, spinj, sigmai, sigmaj, &
                                omegai, omegaj, jval_sq, ivib, jvib, hmat(i,j), ilevel, jlevel, printout, use_debug_print)
        !
      enddo  ! j
    enddo  ! i
    !$omp end parallel do
    !
    if (iverbose>=3) write(out,'("...done!")')
    !
    ! Print debug information
    if (use_debug_print) then
      write(out,'(/"Non-zero matrix elements of the coupled Sigma-Lambda matrix:")')
      write(out, '(A, ES10.2,A)') 'Threshold for printing is ', small_, ' cm^-1'
      write(out,'(A)') 'RV == Rotational-vibrational'
      write(out,'(A)') 'SO == Spin-Orbit interaction'
      write(out,'(A)') 'SS == Spin-Spin interaction'
      write(out,'(A)') 'JS == J.S interaction (aka S-uncoupling)'
      write(out,'(A)') 'LS == L.J interaction (aka L-uncoupling)'
      write(out,'(A)') 'LS == L.S interaction (spin-electronic)'
      !
      do ilevel = 1,Nlambdasigmas
        write(out,'(a)') trim(printout(ilevel))
      enddo
      write(out,'(" "/)')
    endif
    !
    if (iverbose>=4) call TimerStop('Construct the hamiltonian')
    !
    deallocate(printout)
    !
  contains
  
    !---------------------------------------------------------------------------
    ! Helper subroutines to modularize the code and reduce repetition
    !---------------------------------------------------------------------------
    
    subroutine add_bobrot_correction(ibobrot, istate, jstate, ivib, jvib, f_rot)
      integer(ik), intent(in) :: istate, jstate, ivib, jvib
      integer(ik), intent(out) :: ibobrot
      real(rk), intent(inout) :: f_rot
      type(fieldT), pointer :: field
      
      do ibobrot = 1,Nbobrot
        if (bobrot(ibobrot)%istate == istate .and. &
            bobrot(ibobrot)%jstate == jstate .and. istate == jstate) then
          field => bobrot(ibobrot)
          f_rot = f_rot + field%matelem(ivib,jvib)
          exit
        endif
      enddo
    end subroutine add_bobrot_correction
    
    subroutine add_diagonal_spinspin(iss, istate, ivib, jvib, spini, sigmai, hmat_elem, ilevel, printout)
      integer(ik), intent(in) :: istate, ivib, jvib, ilevel
      integer(ik), intent(out) :: iss
      real(rk), intent(in) :: spini, sigmai
      real(rk), intent(inout) :: hmat_elem
      character(len=250), intent(inout) :: printout(:)
      type(fieldT), pointer :: field
      real(rk) :: f_ss
      
      do iss = 1,Nss
        if (spinspin(iss)%istate == istate .and. spinspin(iss)%jstate == istate) then
          field => spinspin(iss)
          f_ss = field%matelem(ivib,jvib) * (3.0_rk*sigmai**2 - spini*(spini+1.0_rk)) * sc
          hmat_elem = hmat_elem + f_ss
          
          if (use_debug_print .and. abs(hmat_elem) > small_) then
            write(printout(ilevel),'(A,F15.3,A)') "SS=", hmat_elem/sc, "; "
          endif
          exit
        endif
      enddo
    end subroutine add_diagonal_spinspin
    
    subroutine add_diagonal_spinrot(isr, istate, ivib, jvib, spini, sigmai, hmat_elem)
      integer(ik), intent(in) :: istate, ivib, jvib
      integer(ik), intent(out) :: isr
      real(rk), intent(in) :: spini, sigmai
      real(rk), intent(inout) :: hmat_elem
      type(fieldT), pointer :: field
      
      do isr = 1,Nsr
        if (spinrot(isr)%istate == istate .and. spinrot(isr)%jstate == istate) then
          field => spinrot(isr)
          hmat_elem = hmat_elem + field%matelem(ivib,jvib) * (sigmai**2 - spini*(spini+1.0_rk)) * sc
          exit
        endif
      enddo
    end subroutine add_diagonal_spinrot
    
    subroutine add_bobvib_correction(ibobvib, istate, ivib, jvib, hmat_elem, ilevel, printout, debug_print)
      integer(ik), intent(in) :: istate, ivib, jvib, ilevel
      integer(ik), intent(out) :: ibobvib
      real(rk), intent(inout) :: hmat_elem
      character(len=250), intent(inout) :: printout(:)
      logical, intent(in) :: debug_print
      type(fieldT), pointer :: field
      real(rk) :: f_bobvib
      character(cl) :: printout_
      
      do ibobvib = 1,Nbobvib
        if (bobvib(ibobvib)%istate == istate .and. bobvib(ibobvib)%jstate == istate) then
          field => bobvib(ibobvib)
          f_bobvib = field%matelem(ivib,jvib)
          hmat_elem = hmat_elem + f_bobvib
          
          if (debug_print .and. abs(f_bobvib) > small_) then
            !$omp critical
            write(printout_,'(i3,"-BV",i3)') ibobvib, ilevel
            printout(ilevel) = trim(printout(ilevel))//trim(printout_)
            write(printout_,'(g12.4)') f_bobvib/sc
            printout(ilevel) = trim(printout(ilevel))//trim(printout_)
            !$omp end critical
          endif
          exit
        endif
      enddo
    end subroutine add_bobvib_correction
    
    subroutine add_L2_coupling(iL2, istate, jstate, ivib, jvib, f_rot, hmat_elem)
      integer(ik), intent(in) :: istate, jstate, ivib, jvib
      integer(ik), intent(out) :: iL2
      real(rk), intent(in) :: f_rot
      real(rk), intent(inout) :: hmat_elem
      type(fieldT), pointer :: field
      
      do iL2 = 1,Nl2
        if (L2(iL2)%istate == istate .and. L2(iL2)%jstate == jstate) then
          field => L2(iL2)
          hmat_elem = hmat_elem + f_rot * field%matelem(ivib,jvib)
          exit
        endif
      enddo
    end subroutine add_L2_coupling
    
    subroutine add_diabatic_coupling(idiab, istate, jstate, ivib, jvib, hmat_elem, ilevel, jlevel, printout, debug_print)
      integer(ik), intent(in) :: istate, jstate, ivib, jvib, ilevel, jlevel
      integer(ik), intent(out) :: idiab
      real(rk), intent(inout) :: hmat_elem
      character(len=250), intent(inout) :: printout(:)
      logical, intent(in) :: debug_print
      integer(ik) :: istate_, jstate_, ipermute
      type(fieldT), pointer :: field
      real(rk) :: f_diabatic
      character(cl) :: printout_
      
      do idiab = 1,Ndiabatic
        field => diabatic(idiab)
        
        do ipermute = 0,1
          if (ipermute == 0) then
            istate_ = field%istate
            jstate_ = field%jstate
          else
            jstate_ = field%istate
            istate_ = field%jstate
          endif
          
          if (ipermute == 1 .and. istate_ == jstate_) cycle
          if (istate /= istate_ .or. jstate /= jstate_) cycle
          
          f_diabatic = field%matelem(ivib,jvib) * sc
          hmat_elem = hmat_elem + f_diabatic
          
          if (debug_print .and. abs(f_diabatic) > small_) then
            !$omp critical
            write(printout_,'(i3,"-DIA",2i3)') idiab, ilevel, jlevel
            printout(ilevel) = trim(printout(ilevel))//trim(printout_)
            write(printout_,'(g12.4)') f_diabatic/sc
            printout(ilevel) = trim(printout(ilevel))//trim(printout_)
            !$omp end critical
          endif
          exit
        enddo
      enddo
    end subroutine add_diabatic_coupling
    
    subroutine add_nac_coupling(iNAC, istate, jstate, ivib, jvib, hmat_elem, ilevel, jlevel, printout, debug_print)
      integer(ik), intent(in) :: istate, jstate, ivib, jvib, ilevel, jlevel
      integer(ik), intent(out) :: iNAC
      real(rk), intent(inout) :: hmat_elem
      character(len=250), intent(inout) :: printout(:)
      logical, intent(in) :: debug_print
      integer(ik) :: istate_, jstate_, ipermute
      type(fieldT), pointer :: field
      real(rk) :: f_nac
      character(cl) :: printout_
      
      do iNAC = 1,Nnac
        field => nac(iNAC)
        
        do ipermute = 0,1
          if (ipermute == 0) then
            istate_ = field%istate
            jstate_ = field%jstate
          else
            jstate_ = field%istate
            istate_ = field%jstate
          endif
          
          if (ipermute == 1 .and. istate_ == jstate_) cycle
          if (istate /= istate_ .or. jstate /= jstate_) cycle
          
          f_nac = field%matelem(ivib,jvib) - field%matelem(jvib,ivib)
          if (ipermute == 1) f_nac = -f_nac
          hmat_elem = hmat_elem + f_nac
          
          if (debug_print .and. abs(hmat_elem) > small_) then
            !$omp critical
            write(printout_,'(i3,"-NC",2i3)') iNAC, ilevel, jlevel
            printout(ilevel) = trim(printout(ilevel))//trim(printout_)
            write(printout_,'(g12.4)') f_nac/sc
            printout(ilevel) = trim(printout(ilevel))//trim(printout_)
            !$omp end critical
          endif
          exit
        enddo
      enddo
    end subroutine add_nac_coupling
    
    subroutine add_JS_coupling(spini, sigmai, sigmaj, omegai, omegaj, jval_sq, f_rot, exclude_JS, &
                              hmat_elem, ilevel, jlevel, printout, debug_print)
      real(rk), intent(in) :: spini, sigmai, sigmaj, omegai, omegaj, jval_sq, f_rot
      logical, intent(in) :: exclude_JS, debug_print
      real(rk), intent(inout) :: hmat_elem
      integer(ik), intent(in) :: ilevel, jlevel
      character(len=250), intent(inout) :: printout(:)
      real(rk) :: f_s, f_t
      character(cl) :: printout_
      
      f_s = sigmaj - sigmai
      f_t = sqrt(spini*(spini+1.0_rk) - sigmai*(sigmai+f_s)) * &
            sqrt(jval_sq - omegai*(omegai+f_s))
      
      if (exclude_JS) f_t = 0.0_rk
      
      hmat_elem = hmat_elem - f_t * f_rot
      
      if (debug_print .and. abs(hmat_elem) > sqrt(small_)) then
        !$omp critical
        write(printout_,'("  J-S(",2i3,")=")') ilevel, jlevel
        printout(ilevel) = trim(printout(ilevel))//trim(printout_)
        write(printout_,'(F12.4,A)') hmat_elem/sc, " ;"
        printout(ilevel) = trim(printout(ilevel))//trim(printout_)
        !$omp end critical
      endif
    end subroutine add_JS_coupling
    
    !---------------------------------------------------------------------------
    ! Non-diagonal spin-spin coupling
    !---------------------------------------------------------------------------
    subroutine add_offdiag_spinspin(iss, istate, jstate, ilambda, jlambda, spini, spinj, &
                                    sigmai, sigmaj, omegai, omegaj, ivib, jvib, hmat_elem, &
                                    ilevel, jlevel, printout, use_debug_print)
      integer(ik), intent(inout) :: iss
      integer(ik), intent(in) :: istate, jstate, ilambda, jlambda, ivib, jvib, ilevel, jlevel
      real(rk), intent(in) :: spini, spinj, sigmai, sigmaj, omegai, omegaj
      real(rk), intent(inout) :: hmat_elem
      character(len=250), intent(inout) :: printout(:)
      logical, intent(in) :: use_debug_print
      !
      type(fieldT), pointer :: field
      integer(ik) :: ipermute, istate_, jstate_, ilambda_we, jlambda_we, isigma2, isigmav, itau
      real(rk) :: sigmai_we, sigmaj_we, spini_, spinj_, q_we, three_j_ref, three_j_, SO
      real(rk) :: sigmai_, sigmaj_, omegai_, omegaj_, f_ss
      character(cl) :: printout_
      
      loop_iss: do iss = 1, Nss
        if (spinspin(iss)%istate /= istate .or. spinspin(iss)%jstate /= jstate .or. &
            spinspin(iss)%istate == spinspin(iss)%jstate) cycle
        
        field => spinspin(iss)
        
        ! Selection rules: Delta J = 0; Delta Omega = 0; Delta S <= 2
        ! Delta Lambda = Delta Sigma = 0 or Delta Lambda = -Delta Sigma = +/- 1
        
        do ipermute = 0, 1
          if (ipermute == 0) then
            istate_ = field%istate
            ilambda_we = field%lambda
            sigmai_we = field%sigmai
            spini_ = field%spini
            jstate_ = field%jstate
            jlambda_we = field%lambdaj
            sigmaj_we = field%sigmaj
            spinj_ = field%spinj
          else ! permute
            jstate_ = field%istate
            jlambda_we = field%lambda
            sigmaj_we = field%sigmai
            spinj_ = field%spini
            istate_ = field%jstate
            ilambda_we = field%lambdaj
            sigmai_we = field%sigmaj
            spini_ = field%spinj
          endif
          
          ! Check if spins match
          if (nint(spini_ - spini) /= 0 .or. nint(spinj_ - spinj) /= 0) cycle
          
          ! Avoid double counting for diagonal permutations
          if (ipermute == 1 .and. istate_ == jstate_ .and. ilambda_we == jlambda_we .and. &
              nint(sigmai_we - sigmaj_we) == 0 .and. nint(spini_ - spinj_) == 0) cycle
          
          ! Check electronic states
          if (istate /= istate_ .or. jstate /= jstate_) cycle
          
          ! Wigner-Eckart theorem reconstruction
          q_we = sigmai_we - sigmaj_we
          three_j_ref = three_j(spini_, 2.0_rk, spinj_, -sigmai_we, q_we, sigmaj_we)
          
          ! Validation check
          if (zDebug .and. abs(three_j_ref) < small_) then
            write(out,"('The Spin-spin field ',2i3,' is incorrect according to Wigner-Eckart')") &
              field%istate, field%jstate
            write(out,"('Check S_i, S_j, Sigma_i, Sigma_j = ',4f9.2)") &
              spini_, spinj_, sigmai_we, sigmaj_we
            stop "The S_i, S_j, Sigma_i, Sigma_j are inconsistent"
          endif
          
          ! Loop over all Sigma combinations
          do isigma2 = -nint(2.0*spini_), nint(2.0*spini_), 2
            sigmai_ = real(isigma2, rk) * 0.5_rk
            sigmaj_ = sigmai_ - q_we
            
            three_j_ = three_j(spini_, 2.0_rk, spinj_, -sigmai_, q_we, sigmaj_)
            SO = (-1.0_rk)**(sigmai_ - sigmai_we) * three_j_ / three_j_ref * field%matelem(ivib, jvib)
            
            ! Apply sigmav symmetry transformation
            do isigmav = 0, 1
              ! Skip if all quantum numbers are zero (avoid double counting)
              if (isigmav == 1 .and. &
                  nint(abs(2.0*sigmai_) + abs(2.0*sigmaj_)) + abs(ilambda_we) + abs(jlambda_we) == 0) cycle
              
              ! Apply sigmav transformation
              ilambda_ = ilambda_we * (-1)**isigmav
              jlambda_ = jlambda_we * (-1)**isigmav
              sigmai_ = sigmai_ * (-1.0_rk)**isigmav
              sigmaj_ = sigmaj_ * (-1.0_rk)**isigmav
              
              omegai_ = sigmai_ + real(ilambda_, rk)
              omegaj_ = sigmaj_ + real(jlambda_, rk)
              
              ! Check selection rules
              if ((ilambda_ - jlambda_) /= -nint(sigmai_ - sigmaj_) .or. &
                  abs(sigmai_ - sigmaj_) > 1 .or. omegai_ /= omegaj_) cycle
              
              ! Check if quantum numbers match basis states
              if (nint(sigmai_ - sigmai) /= 0 .or. nint(sigmaj_ - sigmaj) /= 0 .or. &
                  ilambda_ /= ilambda .or. jlambda_ /= jlambda) cycle
              
              f_ss = SO * sc
              
              ! Apply phase for sigmav transformation
              if (isigmav == 1) then
                itau = -ilambda_ - jlambda_ + nint(spini_ - sigmai_) + nint(spinj_ - sigmaj_)
                if (ilambda_ == 0 .and. poten(istate)%parity%pm == -1) itau = itau + 1
                if (jlambda_ == 0 .and. poten(jstate)%parity%pm == -1) itau = itau + 1
                f_ss = f_ss * (-1.0_rk)**itau
              endif
              
              ! Validation
              if (zDebug) then
                if (nint(omegai - omegai_) /= 0 .or. nint(omegaj - omegaj_) /= 0) then
                  write(out,'(A,f8.1," or omegaj ",f8.1," do not agree with stored values ",f8.1,1x,f8.1)') &
                    "SO: reconstructed omegai", omegai_, omegaj_, omegai, omegaj
                  stop 'SO: wrongly reconstructed omegai or omegaj'
                endif
              endif
              
              hmat_elem = hmat_elem + f_ss
              
              ! Debug printing
              if (use_debug_print .and. abs(hmat_elem) > small_) then
                !$omp critical
                write(printout_, '(i3,"-SS",2i3)') iss, ilevel, jlevel
                printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
                write(printout_, '(g12.4)') f_ss / sc
                printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
                !$omp end critical
              endif
              
              cycle loop_iss
            enddo ! isigmav
          enddo ! isigma2
        enddo ! ipermute
      enddo loop_iss
      
    end subroutine add_offdiag_spinspin

    !---------------------------------------------------------------------------
    ! Spin-spin-o coupling
    !---------------------------------------------------------------------------
    subroutine add_spinspino_coupling(isso, istate, jstate, ilambda, jlambda, spini, &
                                      sigmai, sigmaj, ivib, jvib, hmat_elem, ilevel, jlevel, &
                                      printout, use_debug_print)
      integer(ik), intent(inout) :: isso
      integer(ik), intent(in) :: istate, jstate, ilambda, jlambda, ivib, jvib, ilevel, jlevel
      real(rk), intent(in) :: spini, sigmai, sigmaj
      real(rk), intent(inout) :: hmat_elem
      character(len=250), intent(inout) :: printout(:)
      logical, intent(in) :: use_debug_print
      !
      type(fieldT), pointer :: field
      real(rk) :: f_s, f_t, f_ss
      character(cl) :: printout_
      
      do isso = 1, Nsso
        if (spinspino(isso)%istate == istate .and. spinspino(isso)%jstate == jstate .and. &
            abs(nint(sigmaj - sigmai)) == 1 .and. (ilambda - jlambda) == nint(sigmaj - sigmai)) then
          
          field => spinspino(isso)
          
          f_s = sigmaj - sigmai
          f_t = sqrt(spini*(spini+1.0_rk) - (sigmai+0.5_rk*f_s)*(sigmai)) * &
                sqrt(spini*(spini+1.0_rk) - (sigmai+0.5_rk*f_s)*(sigmai+f_s))
          
          f_ss = field%matelem(ivib, jvib) * f_t * sc
          hmat_elem = hmat_elem + f_ss
          
          ! Debug printing
          if (use_debug_print .and. abs(hmat_elem) > sqrt(small_)) then
            !$omp critical
            write(printout_, '("    SS-o",2i3)') ilevel, jlevel
            printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
            write(printout_, '(g12.4)') hmat_elem / sc
            printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
            !$omp end critical
          endif
          
        endif
      enddo
      
    end subroutine add_spinspino_coupling

    !---------------------------------------------------------------------------
    ! Non-diagonal spin-rotation coupling
    !---------------------------------------------------------------------------
    subroutine add_offdiag_spinrot(isr, istate, jstate, ilambda, jlambda, spini, spinj, &
                                   sigmai, sigmaj, omegai, omegaj, jval_sq, ivib, jvib, &
                                   hmat_elem, ilevel, jlevel, printout, use_debug_print)
      integer(ik), intent(inout) :: isr
      integer(ik), intent(in) :: istate, jstate, ilambda, jlambda, ivib, jvib, ilevel, jlevel
      real(rk), intent(in) :: spini, spinj, sigmai, sigmaj, omegai, omegaj, jval_sq
      real(rk), intent(inout) :: hmat_elem
      character(len=250), intent(inout) :: printout(:)
      logical, intent(in) :: use_debug_print
      !
      type(fieldT), pointer :: field
      integer(ik) :: ipermute, istate_, jstate_, ilambda_, jlambda_, isigmav, itau
      real(rk) :: f_s, f_t, f_sr, f_grid, sigmaj_
      character(cl) :: printout_
      
      do isr = 1, Nsr
        field => spinrot(isr)
        
        ! Case 1: <Sigma,Omega,Lambda|HSR|Sigma+/-1,Omega+/-1,Lambda>
        if (spinrot(isr)%istate == istate .and. spinrot(isr)%jstate == jstate .and. &
            istate == jstate .and. abs(nint(sigmaj - sigmai)) == 1 .and. &
            ilambda == jlambda .and. nint(spini - spinj) == 0) then
          
          f_s = sigmaj - sigmai
          f_t = sqrt(jval_sq - omegai*(omegai+f_s)) * &
                sqrt(spini*(spini+1.0_rk) - sigmai*(sigmai+f_s))
          
          f_sr = field%matelem(ivib, jvib) * f_t * sc
          hmat_elem = hmat_elem + f_sr * 0.5_rk
          
          ! Debug printing
          if (use_debug_print .and. abs(hmat_elem) > sqrt(small_)) then
            !$omp critical
            write(printout_, '("    SR",2i3)') ilevel, jlevel
            printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
            write(printout_, '(g12.4)') hmat_elem / sc
            printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
            !$omp end critical
          endif
          
        endif
        
        ! Case 2: <Sigma,Omega,Lambda|HSR|Sigma+/-1,Omega,Lambda-/+1>
        if (spinrot(isr)%istate == istate .and. spinrot(isr)%jstate == jstate .and. &
            abs(nint(sigmaj - sigmai)) == 1 .and. abs(ilambda - jlambda) == 1 .and. &
            nint(spini - spinj) == 0) then
          
          do ipermute = 0, 1
            if (ipermute == 0) then
              istate_ = field%istate
              ilambda_ = field%lambda
              jstate_ = field%jstate
              jlambda_ = field%lambdaj
            else ! permute
              jstate_ = field%istate
              jlambda_ = field%lambda
              istate_ = field%jstate
              ilambda_ = field%lambdaj
            endif
            
            ! Avoid double counting
            if (ipermute == 1 .and. istate_ == jstate_ .and. ilambda_ == jlambda_) cycle
            
            ! Check electronic states
            if (istate /= istate_ .or. jstate /= jstate_) cycle
            
            ! Apply sigmav transformation
            do isigmav = 0, 1
              if (isigmav == 1 .and. abs(field%lambda) + abs(field%lambdaj) == 0) cycle
              
              ilambda_ = ilambda_ * (-1)**isigmav
              jlambda_ = jlambda_ * (-1)**isigmav
              
              if (ilambda_ /= ilambda .or. jlambda_ /= jlambda) cycle
              
              ! Validation
              if (zDebug) then
                if (spini /= poten(istate)%spini .or. spinj /= poten(jstate)%spini) then
                  write(out,'("SR: reconstructed spini ",f8.1," or spinj ",f8.1, &
                             &" do not agree with stored values ",f8.1,1x,f8.1)') &
                    spini, spinj, poten(istate)%spini, poten(jstate)%spini
                  stop 'SR: wrongly reconstructed spini or spinj'
                endif
              endif
              
              f_grid = field%matelem(ivib, jvib)
              f_s = real(ilambda - jlambda, rk)
              sigmaj_ = sigmai + f_s
              
              if (nint(2.0_rk*sigmaj_) == nint(2.0*sigmaj)) then
                f_t = f_grid
                
                ! Apply phase for sigmav transformation
                if (isigmav == 1) then
                  itau = 0
                  if (ilambda_ == 0 .and. poten(istate)%parity%pm == -1) itau = itau + 1
                  if (jlambda_ == 0 .and. poten(jstate)%parity%pm == -1) itau = itau + 1
                  f_t = f_t * (-1.0_rk)**itau
                endif
                
                f_t = sqrt((spini - f_s*sigmai) * (spini + f_s*sigmai + 1.0_rk)) * f_t
                hmat_elem = hmat_elem - f_t * 0.5_rk
                
                ! Debug printing
                if (use_debug_print .and. abs(hmat_elem) > sqrt(small_)) then
                  !$omp critical
                  write(printout_, '(i3,"-SR",2i3)') isr, ilevel, jlevel
                  printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
                  write(printout_, '(g12.4)') hmat_elem / sc
                  printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
                  !$omp end critical
                endif
                
              endif
            enddo ! isigmav
          enddo ! ipermute
        endif
      enddo ! isr
      
    end subroutine add_offdiag_spinrot

    !---------------------------------------------------------------------------
    ! Spin-orbit coupling
    !---------------------------------------------------------------------------
    subroutine add_spinorbit_coupling(iso, istate, jstate, ilambda, jlambda, spini, spinj, &
                                      sigmai, sigmaj, omegai, omegaj, ivib, jvib, hmat_elem, &
                                      ilevel, jlevel, printout, use_debug_print)
      integer(ik), intent(inout) :: iso
      integer(ik), intent(in) :: istate, jstate, ilambda, jlambda, ivib, jvib, ilevel, jlevel
      real(rk), intent(in) :: spini, spinj, sigmai, sigmaj, omegai, omegaj
      real(rk), intent(inout) :: hmat_elem
      character(len=250), intent(inout) :: printout(:)
      logical, intent(in) :: use_debug_print
      !
      type(fieldT), pointer :: field
      integer(ik) :: ipermute, istate_, jstate_, ilambda_we, jlambda_we, isigma2, isigmav, itau, ilambda_, jlambda_
      real(rk) :: sigmai_we, sigmaj_we, spini_, spinj_, q_we, three_j_ref, three_j_, SO
      real(rk) :: sigmai_, sigmaj_, omegai_, omegaj_, f_t
      character(cl) :: printout_
      
      loop_iso: do iso = 1, Nspinorbits
        field => spinorbit(iso)
        
        ! Selection rules already checked in calling routine
        
        do ipermute = 0, 1
          if (ipermute == 0) then
            istate_ = field%istate
            ilambda_we = field%lambda
            sigmai_we = field%sigmai
            spini_ = field%spini
            jstate_ = field%jstate
            jlambda_we = field%lambdaj
            sigmaj_we = field%sigmaj
            spinj_ = field%spinj
          else ! permute
            jstate_ = field%istate
            jlambda_we = field%lambda
            sigmaj_we = field%sigmai
            spinj_ = field%spini
            istate_ = field%jstate
            ilambda_we = field%lambdaj
            sigmai_we = field%sigmaj
            spini_ = field%spinj
          endif
          
          ! Check if spins match
          if (nint(spini_ - spini) /= 0 .or. nint(spinj_ - spinj) /= 0) cycle
          
          ! Avoid double counting
          if (ipermute == 1 .and. istate_ == jstate_ .and. ilambda_we == jlambda_we .and. &
              nint(sigmai_we - sigmaj_we) == 0 .and. nint(spini_ - spinj_) == 0) cycle
          
          ! Check electronic states
          if (istate /= istate_ .or. jstate /= jstate_) cycle
          
          ! Wigner-Eckart theorem reconstruction
          q_we = sigmai_we - sigmaj_we
          three_j_ref = three_j(spini_, 1.0_rk, spinj_, -sigmai_we, q_we, sigmaj_we)
          
          ! Validation
          if (zDebug .and. abs(three_j_ref) < small_) then
            write(out,"('The Spin-orbit field ',2i3,' is incorrect according to Wigner-Eckart')") &
              field%istate, field%jstate
            write(out,"('Check S_i, S_j, Sigma_i, Sigma_j = ',4f9.2)") &
              spini_, spinj_, sigmai_we, sigmaj_we
            stop "The S_i, S_j, Sigma_i, Sigma_j are inconsistent"
          endif
          
          ! Loop over all Sigma combinations
          do isigma2 = -nint(2.0*spini_), nint(2.0*spini_), 2
            sigmai_ = real(isigma2, rk) * 0.5_rk
            sigmaj_ = sigmai_ - q_we
            
            if (abs(sigmaj_) > spinj_) cycle
            
            three_j_ = three_j(spini_, 1.0_rk, spinj_, -sigmai_, q_we, sigmaj_)
            SO = (-1.0_rk)**(sigmai_ - sigmai_we) * three_j_ / three_j_ref * field%matelem(ivib, jvib)
            
            ! Apply sigmav symmetry transformation
            do isigmav = 0, 1
              if (isigmav == 1 .and. &
                  nint(abs(2.0*sigmai_) + abs(2.0*sigmaj_)) + abs(ilambda_we) + abs(jlambda_we) == 0) cycle
              
              ilambda_ = ilambda_we * (-1)**isigmav
              jlambda_ = jlambda_we * (-1)**isigmav
              sigmai_ = sigmai_ * (-1.0_rk)**isigmav
              sigmaj_ = sigmaj_ * (-1.0_rk)**isigmav
              
              omegai_ = sigmai_ + real(ilambda_, rk)
              omegaj_ = sigmaj_ + real(jlambda_, rk)
              
              ! Check selection rules
              if ((ilambda_ - jlambda_) /= -nint(sigmai_ - sigmaj_) .or. &
                  abs(sigmai_ - sigmaj_) > 1 .or. omegai_ /= omegaj_) cycle
              
              ! Check if quantum numbers match
              if (nint(sigmai_ - sigmai) /= 0 .or. nint(sigmaj_ - sigmaj) /= 0 .or. &
                  ilambda_ /= ilambda .or. jlambda_ /= jlambda) cycle
              
              f_t = SO * sc
              
              ! Apply phase for sigmav transformation
              if (isigmav == 1) then
                itau = -ilambda_ - jlambda_ + nint(spini_ - sigmai_) + nint(spinj_ - sigmaj_)
                if (ilambda_ == 0 .and. poten(istate)%parity%pm == -1) itau = itau + 1
                if (jlambda_ == 0 .and. poten(jstate)%parity%pm == -1) itau = itau + 1
                f_t = f_t * (-1.0_rk)**itau
              endif
              
              ! Validation
              if (zDebug) then
                if (nint(omegai - omegai_) /= 0 .or. nint(omegaj - omegaj_) /= 0) then
                  write(out,'(A,f8.1," or omegaj ",f8.1," do not agree with stored values ",f8.1,1x,f8.1)') &
                    "SO: reconstructed omegai", omegai_, omegaj_, omegai, omegaj
                  stop 'SO: wrongly reconstructed omegai or omegaj'
                endif
              endif
              
              hmat_elem = hmat_elem + f_t
              
              ! Debug printing
              if (use_debug_print .and. abs(hmat_elem) > small_) then
                !$omp critical
                write(printout_, '(i3,"-SO",2i3)') iso, ilevel, jlevel
                printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
                write(printout_, '(g12.4)') f_t / sc
                printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
                !$omp end critical
              endif
              
              cycle loop_iso
            enddo ! isigmav
          enddo ! isigma2
        enddo ! ipermute
      enddo loop_iso
      
    end subroutine add_spinorbit_coupling

    !---------------------------------------------------------------------------
    ! Lx-Ly coupling (L*S and J*L parts)
    !---------------------------------------------------------------------------
    subroutine add_lxly_coupling(ilxly, istate, jstate, ilambda, jlambda, spini, spinj, &
                                 sigmai, sigmaj, omegai, omegaj, jval_sq, ivib, jvib, &
                                 hmat_elem, ilevel, jlevel, printout, use_debug_print)
      integer(ik), intent(inout) :: ilxly
      integer(ik), intent(in) :: istate, jstate, ilambda, jlambda, ivib, jvib, ilevel, jlevel
      real(rk), intent(in) :: spini, spinj, sigmai, sigmaj, omegai, omegaj, jval_sq
      real(rk), intent(inout) :: hmat_elem
      character(len=250), intent(inout) :: printout(:)
      logical, intent(in) :: use_debug_print
      !
      type(fieldT), pointer :: field
      integer(ik) :: ipermute, istate_, jstate_, ilambda_, jlambda_, isigmav, itau
      real(rk) :: spini_, spinj_, f_grid, f_s, f_t, f_l, sigmaj_
      character(cl) :: printout_
      
      loop_ilxly: do ilxly = 1, Nlxly
        field => lxly(ilxly)
        
        ! Validation
        if (zDebug) then
          if (field%istate == field%jstate .or. abs(field%lambda - field%lambdaj) /= 1) then
            write(out,"('The quantum numbers of the L+/Lx field ',2i3,' are inconsistent" // &
                  " with L+ selection rules: ')") field%istate, field%jstate
            write(out,"('Delta Lambda = +/-1')")
            stop "Lx/L+ input is inconsistent with selection rules"
          endif
        endif
        
        do ipermute = 0, 1
          if (ipermute == 0) then
            istate_ = field%istate
            ilambda_ = field%lambda
            spini_ = field%spini
            jstate_ = field%jstate
            jlambda_ = field%lambdaj
            spinj_ = field%spinj
          else ! permute
            jstate_ = field%istate
            jlambda_ = field%lambda
            spinj_ = field%spini
            istate_ = field%jstate
            ilambda_ = field%lambdaj
            spini_ = field%spinj
          endif
          
          ! Avoid double counting
          if (ipermute == 1 .and. istate_ == jstate_ .and. ilambda_ == jlambda_ .and. &
              nint(spini_ - spinj_) == 0) cycle
          
          ! Check electronic states
          if (istate /= istate_ .or. jstate /= jstate_) cycle
          
          ! Apply sigmav transformation
          do isigmav = 0, 1
            if (isigmav == 1 .and. abs(field%lambda) + abs(field%lambdaj) == 0) cycle
            
            ilambda_ = ilambda_ * (-1)**isigmav
            jlambda_ = jlambda_ * (-1)**isigmav
            
            if (istate /= istate_ .or. jstate_ /= jstate .or. &
                ilambda_ /= ilambda .or. jlambda_ /= jlambda) cycle
            
            if (abs(ilambda - jlambda) /= 1) cycle
            
            ! Validation
            if (zDebug) then
              if (spini /= poten(istate)%spini .or. spinj /= poten(jstate)%spini) then
                write(out,'("LJ: reconstructed spini ",f8.1," or spinj ",f8.1, &
                           &" do not agree with stored values ",f8.1,1x,f8.1)') &
                  spini, spinj, poten(istate)%spini, poten(jstate)%spini
                stop 'LJ: wrongly reconstructed spini or spinj'
              endif
            endif
            
            f_grid = field%matelem(ivib, jvib)
            
            ! ===== L*S part (spin-electronic coupling) =====
            ! Selection rule: Delta Sigma = -Delta Lambda
            f_s = real(ilambda - jlambda, rk)
            sigmaj_ = sigmai + f_s
            
            if (nint(2.0_rk*sigmaj_) == nint(2.0*sigmaj)) then
              f_t = f_grid
              
              ! Apply phase for sigmav transformation
              if (isigmav == 1) then
                itau = 0
                if (ilambda_ == 0 .and. poten(istate)%parity%pm == -1) itau = itau + 1
                if (jlambda_ == 0 .and. poten(jstate)%parity%pm == -1) itau = itau + 1
                f_t = f_t * (-1.0_rk)**itau
              endif
              
              f_t = sqrt((spini - f_s*sigmai) * (spini + f_s*sigmai + 1.0_rk)) * f_t
              hmat_elem = hmat_elem + f_t
              
              ! Debug printing
              if (use_debug_print .and. abs(hmat_elem) > sqrt(small_)) then
                !$omp critical
                write(printout_, '(i3,"-LS",2i3)') ilxly, ilevel, jlevel
                printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
                write(printout_, '(g12.4)') hmat_elem / sc
                printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
                !$omp end critical
              endif
            endif
            
            ! ===== L*J part (L-uncoupling) =====
            ! Selection rule: Delta Sigma = 0
            if (nint(2.0_rk*sigmai) == nint(2.0*sigmaj)) then
              f_l = real(jlambda - ilambda, rk)
              
              ! Validation
              if (zDebug) then
                if (nint(2.0_rk*omegaj) /= nint(2.0_rk*(omegai + f_l))) then
                  write(out,'("L*J omegaj ",f8.1," does not agree with assumed ",f8.1," value omegai+/-1")') &
                    omegaj, omegai + f_l
                  stop 'wrongly reconstructed omegaj'
                endif
              endif
              
              f_t = f_grid
              
              ! Apply phase for sigmav transformation
              if (isigmav == 1) then
                itau = 0
                if (ilambda == 0 .and. poten(istate)%parity%pm == -1) itau = itau + 1
                if (jlambda == 0 .and. poten(jstate)%parity%pm == -1) itau = itau + 1
                f_t = f_t * (-1.0_rk)**itau
              endif
              
              ! sqrt((J-f_l*Omega)*(J+f_l*Omega+1)) with f_l = +/-1
              f_t = sqrt(jval_sq - omegai*(omegai + f_l)) * f_t
              hmat_elem = hmat_elem - f_t
              
              ! Debug printing
              if (use_debug_print .and. abs(hmat_elem) > small_) then
                !$omp critical
                write(printout_, '(i3,"-LJ",2i3)') ilxly, ilevel, jlevel
                printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
                write(printout_, '(g12.4)') hmat_elem / sc
                printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
                !$omp end critical
              endif
            endif
            
          enddo ! isigmav
        enddo ! ipermute
      enddo loop_ilxly
      
    end subroutine add_lxly_coupling

    !---------------------------------------------------------------------------
    ! Higher-order diagonal spin-orbit (eta) and spin-spin (theta) (Brown et al. 1987 Eq. 16)
    !---------------------------------------------------------------------------
    subroutine add_diagonal_so_eta_ss_theta(istate, ilambda, ivib, jvib, spini, sigmai, hmat_elem)
      integer(ik), intent(in) :: istate, ilambda, ivib, jvib
      real(rk), intent(in) :: spini, sigmai
      real(rk), intent(inout) :: hmat_elem
      integer(ik) :: ieta
      real(rk) :: s_sq, sig_sq, f_val
      type(fieldT), pointer :: field

      s_sq = spini * (spini + 1.0_rk)
      sig_sq = sigmai * sigmai

      do ieta = 1, Nso_eta
        if (spinorbit_eta(ieta)%istate == istate .and. spinorbit_eta(ieta)%jstate == istate) then
          field => spinorbit_eta(ieta)
          f_val = field%matelem(ivib, jvib) * real(ilambda, rk) * sigmai * &
                  (sig_sq - (3.0_rk * s_sq - 1.0_rk) / 5.0_rk) * sc
          hmat_elem = hmat_elem + f_val
          exit
        endif
      enddo

      do ieta = 1, Nss_theta
        if (spinspin_theta(ieta)%istate == istate .and. spinspin_theta(ieta)%jstate == istate) then
          field => spinspin_theta(ieta)
          f_val = field%matelem(ivib, jvib) * (1.0_rk / 12.0_rk) * &
                  (35.0_rk * sig_sq * sig_sq - 30.0_rk * s_sq * sig_sq + 25.0_rk * sig_sq - &
                   6.0_rk * s_sq + 3.0_rk * s_sq * s_sq) * sc
          hmat_elem = hmat_elem + f_val
          exit
        endif
      enddo
    end subroutine add_diagonal_so_eta_ss_theta

    !---------------------------------------------------------------------------
    ! Lambda-doubling terms (Brown & Merer 1979 for Pi; Brown, Cheung & Merer 1987 for Delta/general |Lambda|)
    !---------------------------------------------------------------------------
    subroutine add_lambda_doubling(ild, istate, jstate, ilambda, jlambda, spini, spinj, &
                                   sigmai, sigmaj, omegai, omegaj, jval_sq, ivib, jvib, &
                                   hmat_elem, ilevel, jlevel, printout, use_debug_print)
      integer(ik), intent(inout) :: ild
      integer(ik), intent(in) :: istate, jstate, ilambda, jlambda, ivib, jvib, ilevel, jlevel
      real(rk), intent(in) :: spini, spinj, sigmai, sigmaj, omegai, omegaj, jval_sq
      real(rk), intent(inout) :: hmat_elem
      character(len=250), intent(inout) :: printout(:)
      logical, intent(in) :: use_debug_print
      !
      type(fieldT), pointer :: field
      integer(ik) :: n_S, n_J, m_ld, two_L
      real(rk) :: f_s1, f_o1, f_s, f_j, f_lo, s_sq
      character(cl) :: printout_

      if (istate /= jstate .or. ilambda == 0 .or. ilambda /= -jlambda .or. nint(spini - spinj) /= 0) return

      two_L = 2 * abs(ilambda)
      n_S = abs(nint(sigmaj - sigmai))
      n_J = abs(nint(omegai - omegaj))

      if (n_S + n_J /= two_L) return
      if ((ilambda - jlambda) /= nint(sigmaj - sigmai) + nint(omegai - omegaj)) return

      s_sq = spini * (spini + 1.0_rk)
      f_s = 1.0_rk
      if (n_S > 0) then
        f_s1 = sign(1.0_rk, sigmai - sigmaj)
        do m_ld = 0, n_S - 1
          f_s = f_s * sqrt(max(0.0_rk, s_sq - (sigmaj + real(m_ld,rk)*f_s1)*(sigmaj + real(m_ld+1,rk)*f_s1)))
        enddo
      endif

      f_j = 1.0_rk
      if (n_J > 0) then
        f_o1 = sign(1.0_rk, omegaj - omegai)
        do m_ld = 0, n_J - 1
          f_j = f_j * sqrt(max(0.0_rk, jval_sq - (omegaj - real(m_ld,rk)*f_o1)*(omegaj - real(m_ld+1,rk)*f_o1)))
        enddo
      endif

      select case (n_S)
      case (4)
        ! ===== Lambda-m doubling (Delta states: n_S = 4, n_J = 0, +0.5 * m_tilde * (S+^4 + S-^4)) =====
        do ild = 1, Nlambdam
          if (lambdam(ild)%istate == istate .and. lambdam(ild)%jstate == jstate) then
            field => lambdam(ild)
            f_lo = field%matelem(ivib, jvib) * f_s * f_j * sc
            hmat_elem = hmat_elem + f_lo * 0.5_rk
          endif
        enddo
      case (3)
        ! ===== Lambda-n doubling (Delta states: n_S = 3, n_J = 1, -0.5 * n_tilde * (S+^3 J+ + S-^3 J-)) =====
        do ild = 1, Nlambdan
          if (lambdan(ild)%istate == istate .and. lambdan(ild)%jstate == jstate) then
            field => lambdan(ild)
            f_lo = field%matelem(ivib, jvib) * f_s * f_j * sc
            hmat_elem = hmat_elem - f_lo * 0.5_rk
          endif
        enddo
      case (2)
        ! ===== Lambda-opq / Lambda-o doubling (n_S = 2, n_J = 2|Lambda|-2, +0.5 * o_tilde * S+-^2 J+-^(2|Lambda|-2)) =====
        do ild = 1, Nlambdaopq
          if (lambdaopq(ild)%istate == istate .and. lambdaopq(ild)%jstate == jstate) then
            field => lambdaopq(ild)
            f_lo = field%matelem(ivib, jvib) * f_s * f_j * sc
            hmat_elem = hmat_elem + f_lo * 0.5_rk
            if (use_debug_print .and. abs(hmat_elem) > sqrt(small_)) then
              !$omp critical
              write(printout_, '("    LO",2i3)') ilevel, jlevel
              printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
              write(printout_, '(g12.4)') hmat_elem / sc
              printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
              !$omp end critical
            endif
          endif
        enddo
      case (1)
        ! ===== Lambda-p2q / Lambda-p doubling (n_S = 1, n_J = 2|Lambda|-1, -0.5 * p_tilde * S+- J+-^(2|Lambda|-1)) =====
        do ild = 1, Nlambdap2q
          if (lambdap2q(ild)%istate == istate .and. lambdap2q(ild)%jstate == jstate) then
            field => lambdap2q(ild)
            f_lo = field%matelem(ivib, jvib) * f_s * f_j * sc
            hmat_elem = hmat_elem - f_lo * 0.5_rk
            if (use_debug_print .and. abs(hmat_elem) > sqrt(small_)) then
              !$omp critical
              write(printout_, '("    LP",2i3)') ilevel, jlevel
              printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
              write(printout_, '(g12.4)') hmat_elem / sc
              printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
              !$omp end critical
            endif
          endif
        enddo
      case (0)
        ! ===== Lambda-q doubling (n_S = 0, n_J = 2|Lambda|, +0.5 * q * J+-^(2|Lambda|)) =====
        do ild = 1, Nlambdaq
          if (lambdaq(ild)%istate == istate .and. lambdaq(ild)%jstate == jstate) then
            field => lambdaq(ild)
            f_lo = field%matelem(ivib, jvib) * f_s * f_j * sc
            hmat_elem = hmat_elem + f_lo * 0.5_rk
            if (use_debug_print .and. abs(hmat_elem) > sqrt(small_)) then
              !$omp critical
              write(printout_, '("    LQ",2i3)') ilevel, jlevel
              printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
              write(printout_, '(g12.4)') hmat_elem / sc
              printout(ilevel) = trim(printout(ilevel)) // trim(printout_)
              !$omp end critical
            endif
          endif
        enddo
      end select

    end subroutine add_lambda_doubling

    
end subroutine Compute_rovibron_Hamiltonian_lambda_S_repres_opt




  subroutine Compute_rovibronic_Hamiltonian_in_omega_vib_representation(iverbose,jval,ngrid,Ntotal,Nomega_states,&
                                                                        sc,icontr,contrenergy,hmat)
    !
    implicit none
    !
    integer(ik),intent(in)   :: iverbose,Nomega_states,ngrid,Ntotal
    real(rk),intent(in)     :: sc,jval
    type(quantaT),intent(in) :: icontr(Ntotal)
    real(rk),intent(in)      :: contrenergy(ngrid*Nomega_states)
    real(rk),intent(out)     :: hmat(Ntotal,Ntotal)
    !
    integer(ik) :: i,j,ivib,ilevel,jlevel,istate,jstate,ilambda,jlambda,imulti,jmulti,iomega,jomega,jvib,alloc
    integer(ik) :: iLplus_omega_,isigmav,ilevel_,jlevel_,ip2q_omega_,iq_omega_
    integer(ik) :: iroot,jroot
    real(rk)  :: sigmai,sigmaj,omegai,omegaj,spini,spinj,f_rot,erot,omegai_,omegaj_,f_w,f_t,f_o2,f_o1,f_lo,f_s
    character(len=250),allocatable :: printout(:)
    character(cl)         :: printout_
    type(fieldT),pointer  :: field,field_i,field_j
    !
    allocate(printout(Ntotal),stat=alloc) ; if (alloc/=0) stop 'cannot allocate printout'
    printout = ''

    hmat = 0
    !
    if (iverbose>=4) call TimerStart('Construct the hamiltonian')
    !
    if (iverbose>=3) write(out,'(/"Construct the hamiltonian matrix")')
    !
    !omp parallel do private(i,ivib,ilevel,istate,sigmai,imulti,ilambda,omegai,spini,iomega,jvib,jlevel,jstate,sigmaj,  &
    !                        jmulti,jlambda,omegaj,spinj,jomega,f_rot,erot,iL2,field,f_l2,f_s,f_t,iso,ibraket,ipermute, &
    !                        istate_,ilambda_,sigmai_,spini_,jstate_,jlambda_,sigmaj_,spinj_,isigmav,omegai_,    &
    !                        omegaj_,itau,ilxly,f_grid,f_l,f_ss) shared(hmat) schedule(guided)
    do i = 1,Ntotal
      !
      ivib    = icontr(i)%ivib
      ilevel  = icontr(i)%ilevel
      iroot   = icontr(i)%iroot
      istate  = icontr(i)%istate
      sigmai  = icontr(i)%sigma
      imulti  = icontr(i)%imulti
      ilambda = icontr(i)%ilambda
      omegai  = icontr(i)%omega
      spini   = icontr(i)%spin
      iomega  = icontr(i)%iomega
      !
      ! the diagonal contribution is the energy from the contracted vibrational solution
      !
      hmat(i,i) = contrenergy(iroot)
      !
      if (iverbose>=6) write(out,'("ilevel,iroot = ",2(i0,2x) )') ilevel,iroot
      !
      do j =i,Ntotal
        !
        jvib    = icontr(j)%ivib
        jlevel  = icontr(j)%ilevel
        jroot   = icontr(j)%iroot
        jstate  = icontr(j)%istate
        sigmaj  = icontr(j)%sigma
        jmulti  = icontr(j)%imulti
        jlambda = icontr(j)%ilambda
        omegaj  = icontr(j)%omega
        spinj   = icontr(j)%spin
        jomega  = icontr(j)%iomega
        !
        ! the centrifugal factor will be needed for different terms
        ! BRot centrifugal (rotational) term, i.e. a correction to f_rot
        !
        if (nint(omegai-omegaj)==0) then
          !
          if (ilevel==jlevel) then
           !
           !do ibrot_omega = 1,NBRot_omega
           !
           field => BRot_omega_tot(iomega,ilevel,jlevel)
           !
           omegai_ = field%omegai
           !
           f_rot = field%matelem(ivib,jvib)
           !
           erot = f_rot*( Jval*(Jval+1.0_rk) - omegai**2)
           !
           hmat(i,j) = hmat(i,j) + erot
           hmat(j,i) = hmat(i,j)  
           !
           !enddo
           !
           ! print out the internal matrix at the first grid point
           if (iverbose>=5.and.abs(erot) >small_) then
             write(printout(i),'(A, F15.3,A)') " RV=", hmat(i,j)/sc, "; "
           endif
           !
          endif  
          !
        endif
        !
        !
        ! BOB centrifugal (rotational) term, i.e. a correction to f_rot
        !
        if (nint(omegai-omegaj)==0.and.NBob_omega>0) then
          !
          field => Bob_omega_tot(iomega,ilevel,jlevel)
          !
          if (field%Nterms/=0) then
            !
            omegai_ = field%omegai
            !
            f_rot = field%matelem(ivib,jvib)
            !
            erot = f_rot*( Jval*(Jval+1.0_rk) - omegai**2)
            !
            hmat(i,j) = hmat(i,j) + erot
            hmat(j,i) = hmat(i,j)  
            !
          endif
          !
        endif
        !
        ! Diabatic = DBOC-like term hbar^2/(2mu) (A A^T)_ij, A = U^T dU/dr
        ! (diagonal for two states with the same Omega, also off-diagonal for more states)
        !
        if (abs(nint(omegaj-omegai))==0.and.NDiab_omega>0) then
          !
          field => Diab_omega_tot(iomega,ilevel,jlevel)
          !
          if (field%Nterms/=0) then
            !
            f_t = 0
            !
            !if (nint(omegai-omegai_)/=0) cycle
            !
            f_t = field%matelem(ivib,jvib)
            !
            hmat(i,j) = hmat(i,j) + f_t*sc
            hmat(j,i) = hmat(i,j)  
            !
            ! print out the internal matrix at the first grid point
            ! print out the internal matrix at the first grid point
            if (zDebug .and. iverbose>=5.and.abs(f_t)>small_) then
              !
              write(printout_,'(" DIA=",2i3)') i,j
              printout(i) = trim(printout(i))//trim(printout_)
              write(printout_,'(g12.4)') f_t
              printout(i) = trim(printout(i))//trim(printout_)
              !
            endif
            !
          endif
          !
        endif
        !
        ! NAC non-diagonal contribution  term
        !
        if (abs(nint(omegaj-omegai))==0.and.NNAC_omega>0) then
          !
          field_i => NAC_omega_tot(iomega,ilevel,jlevel)
          field_j => NAC_omega_tot(iomega,jlevel,ilevel)
          !
          if (field_i%Nterms/=0.and.ilevel/=jlevel) then
            !
            ! NAC_omega_tot(iomega,i,j)%matelem = <i,v|A_ij(r) K1|j,v'>, where A_ij = <i|d/dr|j> = -A_ji 
            ! and K1 = kinmat1 = -12 h^2 d/dr (antisymmetric), so that 
            ! <i,v| -hbar^2/(2mu) (A d/dr + d/dr A) |j,v'> = <i,v|A_ij K1|j,v'> + <j,v'|A_ji K1|i,v>
            !
            f_t = field_i%matelem(ivib,jvib)+field_j%matelem(jvib,ivib)
            !
            hmat(i,j) = hmat(i,j) + f_t
            hmat(j,i) = hmat(i,j) 
            !
            ! print out the internal matrix at the first grid point
            if (zDebug .and. iverbose>=5.and.abs(f_t)>small_) then
              !
              write(printout_,'(" NC",2i3)') i,j
              printout(i) = trim(printout(i))//trim(printout_)
              write(printout_,'(g12.4)') f_t/sc
              printout(i) = trim(printout(i))//trim(printout_)
              !
            endif
            !
          endif
          !
        endif
        !
        !
        ! J*S part (S-uncoupling)
        !
        if (abs(nint(omegaj-omegai))==1.and.NSplus_omega>0) then
          field => S_omega_tot(iomega,jomega,ilevel,jlevel)
          !
          if (field%Nterms/=0) then
            !
            !if (field%Nterms/=0.and.ilevel==jlevel) then
            !
            f_t = 0
            !
            f_w = nint(omegai-omegaj)
            f_s = (omegai-omegaj)
            !
            f_t = sqrt( jval* (jval +1.0_rk)-omegai*(omegai-f_s) )*field%matelem(ivib,jvib)
            !
            hmat(i,j) = hmat(i,j) - f_t
            hmat(j,i) = hmat(i,j)  
            !
            ! print out the internal matrix at the first grid point
            if (zDebug .and. iverbose>=5.and.abs(f_t)>sqrt(small_)) then
              write(printout_,'("  J-S(",2i3,")=")') i,j
              printout(i) = trim(printout(i))//trim(printout_)
              if (abs(hmat(i,j))>sqrt(small_)) then
                write(printout_,'(F12.4, A)') -f_t/sc, " ;"
                printout(i) = trim(printout(i))//trim(printout_)
              endif
            endif
            !
          endif
          !
        endif
        !
        ! J*L parts
        !
        ! Also check that L+ is consistent with the selection rules
        !
        if (abs(nint(omegaj-omegai))==1.and.NLplus_omega>0) then
          !
          ! The L+ objects in the Omega representation are defined for Omega_i = Omega_j + 1 only
          ! (the sigma_v-related components are already included in each Omega-block), i.e.
          ! for Omega_i = Omega_j - 1 the transposed matrix elements are used
          !
          if (nint(omegai-omegaj)==1) then
            field => L_omega_tot(iomega,jomega,ilevel,jlevel)
          else
            field => L_omega_tot(jomega,iomega,jlevel,ilevel)
          endif
          !
          if (field%Nterms/=0) then
            !
            if (nint(omegai-omegaj)==1) then
              f_t = field%matelem(ivib,jvib)
            else
              f_t = field%matelem(jvib,ivib)
            endif
            !
            ! L*J part (L-uncoupling): omega changes by 1 (via J+/-) exactly as l_omega
            ! sqrt( J(J+1)-Omega_i*Omega_j ), as in the Lambda-Sigma representation
            !
            f_t = sqrt( jval* (jval +1.0_rk)-omegai*omegaj )*f_t
            !
            hmat(i,j) = hmat(i,j) - f_t
            hmat(j,i) = hmat(i,j)  
            !
            ! print out the internal matrix at the first grid point
            if (zDebug .and. iverbose>=5.and.abs(f_t)>small_) then
              write(printout_,'("  LJ",2i3)') i,j
              printout(i) = trim(printout(i))//trim(printout_)
              write(printout_,'(g12.4)') -f_t/sc
              printout(i) = trim(printout(i))//trim(printout_)
            endif
            !
          endif
          !
        endif
        !
        ! Spin-rotation 1st type (J*S)
        !
        ! selection rules
        !
        if (abs(nint(omegaj-omegai))==1.and.NSR_omega>0) then
          !
          ! Non-diagonal spin-rotaion term
          !
          field => SR_omega_tot(iomega,jomega,ilevel,jlevel)
          !
          if (field%Nterms/=0) then
            !
            ! Only one option is possible in the Omega representaion
            ! 1. <Omega|HSR|Omega+/-1>
            !
            !do isigmav = 0,1
            !  !
            !  ! the permutation is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
            !  ! avoid the double counting.
            !  if( isigmav==1.and. abs( field%iomega ) + abs( field%jomega )==0 ) cycle
                !!  !
            !  ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
            !  omegai_ = omegai_*(-1)**isigmav
            !  omegaj_ = omegaj_*(-1)**isigmav
            !
            ! (SR_omega_tot are defined for both Omega_i = Omega_j +/- 1)
            !
            f_w = nint(omegai-omegaj)
            !
            f_t = sqrt( jval* (jval +1.0_rk)-omegai*(omegai-f_w) )*field%matelem(ivib,jvib)
            !
            hmat(i,j) = hmat(i,j) + f_t*0.5_rk
            hmat(j,i) = hmat(i,j)  
            !
            !enddo
            !
            ! print out the internal matrix at the first grid point
            if (zDebug .and. iverbose>=5.and.abs(hmat(i,j))>sqrt(small_)) then
              write(printout_,'("    SR",2i3)') i,j
              printout(i) = trim(printout(i))//trim(printout_)
              if (abs(hmat(i,j))>sqrt(small_)) then
                write(printout_,'(g12.4)') hmat(i,j)/sc
                printout(i) = trim(printout(i))//trim(printout_)
              endif
            endif
            !
          endif
          !
        endif
        !
        ! lambda doubling p2q
        !
        if (abs(nint(omegaj-omegai))==1) then
          !
          loop_p2q_omega : do ip2q_omega_ =1,Np2q_omega
            !
            stop 'p2q not implemented'
            !
            field => p2q_omega_obj(ip2q_omega_)
            !
            omegai_ = field%omegai
            omegaj_ = field%omegaj
            ilevel_ = field%ilevel
            jlevel_ = field%jlevel
            !
            if ( nint(omegai_-omegai)/=0.or.nint(omegaj_-omegaj)/=0) cycle
            if (ilevel_/=ilevel.or.jlevel_/=jlevel) cycle
            !
            f_t = field%matelem(ivib,jvib)
            !
            ! proceed only if the quantum numbers of the field equal to the corresponding <i| and |j> quantum numbers:
            !
            if( nint(omegai_-omegai)/=0.or.nint(omegaj_-omegaj)/=0 ) cycle
            !
            ! L*J part of p2q
            !
            !  omega should change by 1 (via J+/-) exactly as l_omega
            f_w = nint(omegai-omegaj)
            !
            f_t = sqrt( jval* (jval +1.0_rk)-omegaj*(omegaj+f_w) )*field%matelem(ivib,jvib)
            !
            hmat(i,j) = hmat(i,j) - f_t*0.5_rk
            hmat(j,i) = hmat(i,j)  
            !
            ! print out the internal matrix at the first grid point
            if (zDebug .and. iverbose>=5.and.abs(f_t)>small_) then
              write(printout_,'(i3,"-LJ",2i3)') ip2q_omega_,i,j
              printout(i) = trim(printout(i))//trim(printout_)
              write(printout_,'(g12.4)') -f_t/sc
              printout(i) = trim(printout(i))//trim(printout_)
            endif
            !
          enddo loop_p2q_omega
          !
        endif
        !
        ! lambda-doubling q
        !
        ! selection rules
        !
        if (abs(nint(omegaj-omegai))==2) then
          !
          do iq_omega_ = 1,Nq_omega
            !
            stop 'iq not implemented'
            !
            field => q_omega_obj(iq_omega_)
            !
            omegai_ = field%omegai
            omegaj_ = field%omegaj
            ilevel_ = field%ilevel
            jlevel_ = field%jlevel
            !
            if ( nint(omegai_-omegai)/=0.or.nint(omegaj_-omegaj)/=0) cycle
            if (ilevel_/=ilevel.or.jlevel_/=jlevel) cycle
            !
            ! Only one option is possible in the Omega representaion
            ! 1. <Omega|Hq|Omega+/-2>
            !
            ! proceed only if the quantum numbers of the field equal to the corresponding <i| and |j> quantum numbers:
            !
            if( nint(omegai_-omegai)/=0.or.nint(omegaj_-omegaj)/=0 ) cycle
            !
            f_o2 = omegaj-omegai
            f_o1 = sign(1.0_rk,f_o2)
            !
            f_t = sqrt( jval*(jval+1.0_rk)-(omegaj     )*(omegaj-f_o1) )*&
                  sqrt( jval*(jval+1.0_rk)-(omegaj-f_o1)*(omegaj-f_o2) )
            !
            f_lo = field%matelem(ivib,jvib)*f_t
            !
            hmat(i,j) = hmat(i,j) + f_lo*0.5_rk
            hmat(j,i) = hmat(i,j)  
            !
            ! print out the internal matrix at the first grid point
            if (zDebug .and. iverbose>=5.and.abs(hmat(i,j))>sqrt(small_)) then
              write(printout_,'("    q",2i3)') i,j
              printout(i) = trim(printout(i))//trim(printout_)
              if (abs(hmat(i,j))>sqrt(small_)) then
                write(printout_,'(g12.4)') hmat(i,j)/sc
                printout(i) = trim(printout(i))//trim(printout_)
              endif
            endif
            !
          enddo
          !
        endif
        !
      enddo  ! j
    enddo  ! i
    !omp end parallel do
    !
    if (iverbose>=3) write(out,'("...done!")')
    !
    if (zDebug .and. iverbose>=5) then
      ! print out the structure of the submatrix
      !
      write(out,'(/"Non-zero matrix elements of the coupled Omega matrix:")')
      write(out, '(A, ES10.2,A)') 'Threshold for printing is ', small_, ' cm^-1'
      write(out,'(A)') 'RV == Rotational-vibrational'
      write(out,'(A)') 'SO == Spin-Orbit interaction'
      write(out,'(A)') 'SS == Spin-Spin interaction'
      write(out,'(A)') 'JS == J.S interaction (aka S-uncoupling)'
      write(out,'(A)') 'LS == L.J interaction (aka L-uncoupling)'
      write(out,'(A)') 'LS == L.S interaction (spin-electronic)'
      !
      do i = 1,Ntotal
        if (trim( printout(i) )/="") then 
          write(out,'(a)') trim( printout(i) )
        endif
      enddo
      write(out,'(" "/)')
      !
    endif
    !
    if (iverbose>=4) call TimerStop('Construct the hamiltonian')
    !
    deallocate(printout)
    !
  end subroutine Compute_rovibronic_Hamiltonian_in_omega_vib_representation
  
   
  !
  !  vibrational reduced density of a rovibronic eigenstate at the igrid point

  function vibrational_reduced_density(igrid,Ntotal,Nvib,Nlambdasigmas,ilambdasigmas_v_icontr,npoints_last,vec,psi_in) &
    result (psi_vib)
    !
    integer(ik),intent(in) :: igrid,Ntotal,Nvib,Nlambdasigmas,npoints_last,ilambdasigmas_v_icontr(Nvib,Nlambdasigmas)
    real(rk),intent(in)    :: vec(Ntotal),psi_in(grid%npoints)
    real(rk)    :: psi_vib,vec_t
    integer(ik) :: k,k_,ivib,jvib,ilevel

    !
    if (igrid>grid%npoints-npoints_last) then
      !
      psi_vib = psi_in(igrid)
      return
      !
    endif
    !
    psi_vib = 0
    do ilevel = 1,Nlambdasigmas
      !
      do ivib =1,Nvib
        !
        k = ilambdasigmas_v_icontr(ivib,ilevel)
        !
        if (k==0) cycle
        !
        vec_t = vec(k)*vibrational_contrfunc(igrid,ivib)
        !
        do jvib =1,Nvib
          !
          k_ = ilambdasigmas_v_icontr(jvib,ilevel)
          !
          if (k_==0) cycle
          !
          psi_vib = psi_vib + vec_t*vec(k_)*vibrational_contrfunc(igrid,jvib)
          !
        enddo
        !
      enddo
    enddo
    !
  end function vibrational_reduced_density
  !
  
  !
  !  vibrational reduced density of a rovibronic eigenstate at the igrid point

  subroutine vibrational_reduced_density_rho(Ntotal,Nvib,Nlambdasigmas,ilambdasigmas_v_icontr,ifirst,vec,psi_vib)
    !
    integer(ik),intent(in) :: Ntotal,Nvib,Nlambdasigmas,ilambdasigmas_v_icontr(Nvib,Nlambdasigmas),ifirst
    real(rk),intent(in)    :: vec(Ntotal)
    real(rk),intent(out)   :: psi_vib(grid%npoints)
    integer(ik) :: k,k_,ivib,jvib,ilevel,alloc
    real(rk),allocatable  :: T(:,:)

    allocate(T(Nvib,Nvib),stat=alloc)
    if (alloc/=0) stop 'vibrational_reduced_density_rho error: Cannot T'
    T = 0
    !
    do ilevel = 1,Nlambdasigmas
      !
      do ivib =1,Nvib
        !
        k = ilambdasigmas_v_icontr(ivib,ilevel)
        !
        if (k==0) cycle
        !
        do jvib =1,Nvib
          !
          k_ = ilambdasigmas_v_icontr(jvib,ilevel)
          !
          if (k_==0) cycle
          !
          T(ivib,jvib)  = T(ivib,jvib) + vec(k_)*vec(k)
          !
        enddo
      enddo
    enddo
    !
    psi_vib = 0
    !
    do ivib =1,Nvib 
      do jvib =1,Nvib 
        !
        psi_vib(ifirst:) = psi_vib(ifirst:) +  vibrational_contrfunc(ifirst:,ivib)*T(ivib,jvib)*vibrational_contrfunc(ifirst:,jvib)
        !
      enddo
    enddo
    !
    deallocate(T)
    !
  end subroutine vibrational_reduced_density_rho  



  !
  !  vibrational reduced density of a rovibronic eigenstate at the igrid point

  subroutine calculate_state_expectation_value_of_r(Ntotal,Nvib,Nlambdasigmas,ilambdasigmas_v_icontr,ifirst,vec,sum_wv,rexpect)
    !
    integer(ik),intent(in) :: Ntotal,Nvib,Nlambdasigmas,ilambdasigmas_v_icontr(Nvib,Nlambdasigmas),ifirst
    real(rk),intent(in)    :: vec(Ntotal)
    real(rk),intent(out)   :: sum_wv
    real(rk),intent(out),optional   :: rexpect
    integer(ik) :: k,k_,ivib,jvib,ilevel,alloc
    real(rk),allocatable  :: T(:,:),fgrid(:)

    real(rk), allocatable, dimension(:,:) :: temp_matrix1

    allocate(T(Nvib,Nvib),fgrid(grid%npoints),stat=alloc)
    if (alloc/=0) stop 'vibrational_reduced_density_rho error: Cannot T,fgrid'
    !
    T = 0
    !
    do ilevel = 1,Nlambdasigmas
      !
      do ivib =1,Nvib
        !
        k = ilambdasigmas_v_icontr(ivib,ilevel)
        !
        if (k==0) cycle
        !
        do jvib =1,Nvib
          !
          k_ = ilambdasigmas_v_icontr(jvib,ilevel)
          !
          if (k_==0) cycle
          !
          T(ivib,jvib)  = T(ivib,jvib) + vec(k_)*vec(k)
          !
        enddo
      enddo
    enddo
    !
    if (present(rexpect)) then 
      !
      allocate(temp_matrix1(grid%npoints, Nvib) ,stat=alloc)
      if (alloc/=0) stop 'vibrational_reduced_density_rho error: allocation error'
      !! matmul -- faster for large enough problems (with more npoints/nvib) at the cost of long spinning times at blas omp barriers
      ! Compute left matmux
      ! version with one matmux and one SP is faster, but still not optimal
      call DGEMM('N', 'N', grid%npoints, Nvib, Nvib, &
                1.0_rk, vibrational_contrfunc, grid%npoints, T, Nvib, &
                0.0_rk, temp_matrix1, grid%npoints)

      ! Compute fgrid as dot products of rows in vib*T and vib
      !!$omp parallel default (shared)
      !!$omp do
      do k = 1, size(fgrid)
          fgrid(k) = dot_product(temp_matrix1(k,:), vibrational_contrfunc(k,:))
      end do
      !!$omp enddo
      !!$omp end parallel

      deallocate(temp_matrix1)

      !
      rexpect = sum( grid%r(:) * fgrid(:) )
      !
      ! integrated density
      !
      !fgrid = 0
      !
      !do ivib =1,Nvib 
      !  do jvib =1,Nvib 
      !    !
      !    fgrid(ifirst:) = fgrid(ifirst:) +  vibrational_contrfunc(ifirst:,ivib)*T(ivib,jvib)*vibrational_contrfunc(ifirst:,jvib)
      !    !
      !  enddo
      !enddo
      !
      sum_wv = sum(fgrid(ifirst:))
      !
    else
      !
      ! integrated density
      !
      fgrid = 0
      !
      do ivib =1,Nvib 
        do jvib =1,Nvib 
          !
          fgrid(ifirst:) = fgrid(ifirst:) +  vibrational_contrfunc(ifirst:,ivib)*T(ivib,jvib)*vibrational_contrfunc(ifirst:,jvib)
          !
        enddo
      enddo
      !
      sum_wv = sum(fgrid(ifirst:))
      !      
    endif
    !
    deallocate(T,fgrid)
    !
  end subroutine calculate_state_expectation_value_of_r


  !
  !  vibrational reduced density of a rovibronic eigenstate at the igrid point in the omega representation

  function vibrational_reduced_density_omega(jval,igrid,Ntotal,totalroots,npoints_last,icontrvib,vec,psi_in) result (psi_vib)
    !
    integer(ik),intent(in)   :: igrid,Ntotal,totalroots,npoints_last
    real(rk),intent(in)      :: jval,vec(Ntotal),psi_in(grid%npoints)
    type(quantaT),intent(in) :: icontrvib(:)
    !
    real(rk)    :: psi_vib,vec_t,omegai,omegaj
    integer(ik) :: i,j,ilevel,jlevel,iroot,jroot,ipar,jpar,ich,k

    !
    if (igrid>grid%npoints-npoints_last) then
      !
      psi_vib = psi_in(igrid)
      return
      !
    endif
    !
    psi_vib = 0
    !
    i = 0
    !
    do iroot = 1,totalroots
       !
       omegai = icontrvib(iroot)%omega
       ilevel = icontrvib(iroot)%ilevel
       !
       if (abs(omegai)>jval) cycle
       !
       do ipar = 1,2
          !
          if (nint(2.0_rk*omegai)==0.and.ipar==2) cycle
          !
          i = i + 1
          !
          if (vibrational_Nchannels==1) then
            vec_t = vec(i)*vibrational_contrfunc(igrid,iroot)
          else
            vec_t = vec(i)
          endif
          !
          j = 0
          !
          do jroot = 1,totalroots
             !
             omegaj = icontrvib(jroot)%omega
             jlevel = icontrvib(jroot)%ilevel
             !
             if (abs(omegaj)>jval) cycle
             !
             do jpar = 1,2
                !
                if (nint(2.0_rk*omegaj)==0.and.jpar==2) cycle
                !
                j = j + 1
                !
                if (nint(omegai-omegaj)/=0.or.ilevel/=jlevel) cycle
                !
                ! only the same Omega-components (+Omega or -Omega) contribute to the density
                if (ipar/=jpar) cycle
                !
                if (vibrational_Nchannels==1) then
                  psi_vib = psi_vib + vec_t*vec(j)*vibrational_contrfunc(igrid,jroot)
                else
                  ! coupled Omega basis set: sum over the channel components
                  do ich = 1,vibrational_Nchannels
                    k = (ich-1)*grid%npoints+igrid
                    psi_vib = psi_vib + vec_t*vec(j)*vibrational_contrfunc(k,iroot)*vibrational_contrfunc(k,jroot)
                  enddo
                endif
                !
             enddo
          enddo
          !
       enddo
    enddo
    !
  end function vibrational_reduced_density_omega
  !

  subroutine vibrational_reduced_density_omega_fast(jval,Ntotal,totalroots,icontrvib,ifirst,psi_in,psi_vib)
    !
    integer(ik),intent(in)   :: Ntotal,totalroots,ifirst
    real(rk),intent(in)      :: jval,psi_in(grid%npoints)
    type(quantaT),intent(in) :: icontrvib(:)
    real(rk),intent(out)     :: psi_vib(grid%npoints)
    !
    real(rk)    :: omegai,omegaj
    integer(ik) :: i,j,ilevel,jlevel,iroot,jroot,ipar,jpar,alloc,ich,k
    real(rk),allocatable  :: T(:,:)

    allocate(T(totalroots,totalroots),stat=alloc)
    if (alloc/=0) stop 'vibrational_reduced_density_omega_fast error: Cannot allocate T'
    T = 0
    !
    i = 0 
    !
    do iroot = 1,totalroots
       !
       omegai = icontrvib(iroot)%omega
       ilevel = icontrvib(iroot)%ilevel
       !
       if (abs(omegai)>jval) cycle
       !
       do ipar = 1,2
          !
          if (nint(2.0_rk*omegai)==0.and.ipar==2) cycle
          !
          i = i + 1
          !
          j = 0
          !
          do jroot = 1,totalroots
             !
             omegaj = icontrvib(jroot)%omega
             jlevel = icontrvib(jroot)%ilevel
             !
             if (abs(omegaj)>jval) cycle
             !
             do jpar = 1,2
                !
                if (nint(2.0_rk*omegaj)==0.and.jpar==2) cycle
                !
                j = j + 1
                !
                if (nint(omegai-omegaj)/=0.or.ilevel/=jlevel) cycle
                !
                if (ipar/=jpar) cycle
                !
                T(iroot,jroot) = T(iroot,jroot) + psi_in(i)*psi_in(j)
                !
             enddo
          enddo
          !
       enddo
    enddo
    !
    do iroot = 1,totalroots
       !
       do jroot = 1,totalroots
          !
          if (vibrational_Nchannels==1) then
            psi_vib(ifirst:) = psi_vib(ifirst:) +  &
                              vibrational_contrfunc(ifirst:,iroot)*T(iroot,jroot)*vibrational_contrfunc(ifirst:,jroot)
          else
            !
            ! coupled Omega basis set: sum over the channel components
            !
            if (abs(T(iroot,jroot))<tiny(1.0_rk)) cycle
            !
            do ich = 1,vibrational_Nchannels
              k = (ich-1)*grid%npoints
              psi_vib(ifirst:) = psi_vib(ifirst:) +  &
                     vibrational_contrfunc(k+ifirst:k+grid%npoints,iroot)*T(iroot,jroot)*&
                     vibrational_contrfunc(k+ifirst:k+grid%npoints,jroot)
            enddo
            !
          endif
          !
       enddo
    enddo
    !
    deallocate(T)
    !
  end subroutine vibrational_reduced_density_omega_fast

  !
  ! Kinetic energy matrix (kinmat) and, optionally, the matrix of the first derivative d/dr (kinmat1) on the grid,
  ! both in the scaled units of the vibrational Hamiltonian used in Duo (i.e. multiplied by sc = 12 h^2 mu/aston), 
  ! in the form required for the vibrational kinetic energy -(hbar^2/2mu) d^2/dr^2 (kinmat) 
  ! and for the NAC/BOB-vib terms (kinmat1 = -12 h^2 <i|d/dr|j>). 
  ! For the Lobatto DVR the Lobatto weights and the derivatives of the Lobatto shape functions
  ! (LobWeights, LobDerivs) can be provided by the caller; if not present they are computed here. 
  !
  subroutine kinetic_energy_grid_points(ngrid,kinmat,kinmat1,LobWeights,LobDerivs)
    !
    integer(ik),intent(in)  :: ngrid
    real(rk),intent(inout)  :: kinmat(ngrid,ngrid)
    real(rk),intent(inout),optional  :: kinmat1(ngrid,ngrid)
    real(rk),intent(in),optional  :: LobWeights(ngrid),LobDerivs(ngrid,ngrid)
    real(rk),allocatable  :: vibTmat(:,:),LobAbs_(:),LobWeights_(:),LobDerivs_(:,:)
    integer(ik)   :: jgrid,igrid,alloc
    !
    kinmat  = 0
    if (present(kinmat1)) kinmat1 = 0
    !
    if (trim(solution_method)=="LOBATTO") then
      allocate(vibTmat(ngrid,ngrid),stat=alloc)
      call ArrayStart('vibTmat',alloc,size(vibTmat),kind(vibTmat))
    endif
    !
    select case(solution_method)
      !
    case ("5POINTDIFFERENCES")
      !
      !$omp parallel do private(igrid) shared(kinmat,kinmat1) schedule(dynamic)
      do igrid =1, ngrid
        !
        kinmat(igrid,igrid) = kinmat(igrid,igrid) + d2dr(igrid)
        !
        ! The nondiagonal matrix elemenets are:
        ! The vibrational kinetic energy operator will connect only the
        ! neighbouring grid points igrid+/1 and igrid+/2.
        !
        ! Comment by Lorenzo Lodi
        ! The following method corresponds to approximating the second derivative of the wave function
        ! psi''  by the 5-point finite difference formula:
        !
        ! f''(0) = [-f(-2h) +16*f(-h) - 30*f(0) +16*f(h) - f(2h) ] / (12 h^2)  + O( h^4 )
        !
        if (igrid>1) then
          kinmat(igrid,igrid-1) = -16.0_rk*z(igrid-1)*z(igrid)
          kinmat(igrid-1,igrid) = kinmat(igrid,igrid-1)
        endif
        !
        if (igrid>2) then
          kinmat(igrid,igrid-2) = z(igrid-2)*z(igrid)
          kinmat(igrid-2,igrid) = kinmat(igrid,igrid-2)
        endif
        !
        if (present(kinmat1)) then
          !
          ! f'(0) = [ f(h) - f(-h) ] / (2 h)
          ! kinetic factor is  12*h**2/(2*h) = 6*h
          ! The same sign convention as for SINC and LOBATTO is used: kinmat1 = -12 h^2 d/dr
          ! (previously +12 h^2 d/dr, which gave the opposite sign of the NAC terms for 5POINTDIFFERENCES)
          !
          if (igrid>1) then
            kinmat1(igrid,igrid-1) = z(igrid-1)*hstep*6.0_rk
            kinmat1(igrid-1,igrid) = -kinmat1(igrid,igrid-1)
          endif
          !
        endif
        !
      enddo
      !$omp end parallel do
      !
    case("SINC")
      !
      ! Colbert Miller sinc DVR (works only for uniform grids at the moment)
      ! This is the `simple' sinc DVR version, derived for the range (-infty, +infty).
      if( grid%nsub /=0) then
        write(out, '(A)') 'Sorry, at the moment only uniformely-spaced grids (type 0) can be used with the SINC method.'
        write(out, '(A)') 'Use SOLUTIONMETHOD 5PointDifferences for non uniformely-spaced grids.'
        stop
      endif
      !
      !$omp parallel do private(igrid,jgrid) shared(kinmat,kinmat1) schedule(dynamic)
      do igrid =1, ngrid
        !
        kinmat(igrid,igrid) = kinmat(igrid,igrid) +(12._rk)* pi**2 / 3._rk
        !
        ! the standard sinc DVR expression is multiplied by -12*hstep^2 to make it agree with the KE form used in finite differences
        !
        do jgrid =igrid+1, ngrid
          kinmat(igrid,jgrid) = +(12._rk)*2._rk* real( (-1)**(igrid+jgrid), rk) / real(igrid - jgrid, rk)**2
          kinmat(jgrid,igrid) = kinmat(igrid,jgrid)
        enddo
        !
        if (present(kinmat1)) then
          !
          ! f'(0) = (-1)^(i+j)/(i-j)/h
          ! kinetic factor is  12*h**2/(h)
          !
          do jgrid =igrid+1, ngrid
            kinmat1(igrid,jgrid) = -(12._rk)*real( (-1)**(igrid+jgrid), rk)*hstep/ real(igrid - jgrid, rk)
            kinmat1(jgrid,igrid) = -kinmat1(igrid,jgrid)
          enddo
          !
        endif
        !
      enddo
      !$omp end parallel do
      !
    case("LOBATTO")
      ! 
      ! Implements a DVR method based on Lobatto quadrature
      ! Requires the Lobatto nonuniform grid to work
      !
      !write(out, '(A)') 'The Lobatto DVR method is temporally disabled; contact TroveMaster'
      !stop 'The Lobatto DVR method is temporally disabled'
      !
      if ( mod(ngrid,2)==1 ) then
        write(out, '(A,i14)') 'Illegal Ngrid for Lobatto DVR: currently it does not work with odd Ngrid values',Ngrid
        stop 'The Lobatto DVR method currently only works with even Ngrid values'
      endif  
      !
      if(grid%nsub /= 6) then
        write(out, '(A)') 'The Lobatto DVR method only works with the'
        write(out, '(A)') 'Lobatto grid (grid type 6).'
        stop 'The Lobatto DVR method only works with the Lobatto grid (grid type 6)'
      endif
      !
      ! Lobatto weights w_k and derivatives of the normalised Lobatto shape functions,
      ! LobDerivs(n,k) = u_n'(r_k), u_n(r) = L_n(r)/sqrt(w_n), with L_n(r) the Lagrange interpolating polynomials,
      ! are computed here unless provided by the caller
      !
      if (present(LobWeights).and.present(LobDerivs)) then
        !
        call Lobatto_kinetic_and_derivative_matrices(ngrid,LobWeights,LobDerivs,vibTmat,kinmat,kinmat1)
        !
      else
        !
        allocate(LobAbs_(ngrid),LobWeights_(ngrid),LobDerivs_(ngrid,ngrid),stat=alloc)
        call ArrayStart('LobDerivs_',alloc,size(LobDerivs_),kind(LobDerivs_))
        call ArrayStart('LobDerivs_',alloc,size(LobWeights_),kind(LobWeights_))
        call ArrayStart('LobDerivs_',alloc,size(LobAbs_),kind(LobAbs_))
        !
        call LobattoAbsWeights(LobAbs_,LobWeights_,ngrid,grid%rmin,grid%rmax)
        call derLobattoMat(LobDerivs_,ngrid-2,LobAbs_,LobWeights_)
        !
        call Lobatto_kinetic_and_derivative_matrices(ngrid,LobWeights_,LobDerivs_,vibTmat,kinmat,kinmat1)
        !
        deallocate(LobAbs_,LobWeights_,LobDerivs_)
        call ArrayStop('LobDerivs_')
        !
      endif
      !
    case default
        write(out, '(A)') 'Error: unrecognized solution method' // trim(solution_method)
        write(out, '(A)') 'Possible options are: '
        write(out, '(A)') '                      5POINTDIFFERENCES'
        write(out, '(A)') '                      SINC'
        write(out, '(A)') '                      LOBATTO'
    end select
    !
    if (trim(solution_method)=="LOBATTO") then
      deallocate(vibTmat)
      call ArrayStop('vibTmat')
    endif
    !
  end subroutine kinetic_energy_grid_points
  !
  !
  ! Lobatto DVR: the kinetic energy matrix
  !    kinmat(i,j) = 12 h^2 sum_k w_k u_i'(r_k) u_j'(r_k)  (= 12 h^2 <u_i'|u_j'>, exact with the Lobatto quadrature)
  ! and, optionally, the matrix of d/dr, kinmat1 = -12 h^2 (D-D^T)/2, where
  !    D(i,j) = <u_i|d/dr|u_j> = sqrt(w_i) u_j'(r_i)  (exact with the Lobatto quadrature).
  ! D+D^T is non-zero only for the two boundary points (surface terms u_i*u_j at rmin and rmax), which are removed by
  ! the antisymmetrisation, as for the anti-Hermitian sinc-DVR derivative matrix; the same convention as for the
  ! SINC method is used. Here LobDerivs(n,k) = u_n'(r_k) and LobWeights(k) = w_k; vibTmat is a work array.
  !
  subroutine Lobatto_kinetic_and_derivative_matrices(ngrid,LobWeights,LobDerivs,vibTmat,kinmat,kinmat1)
    !
    integer(ik),intent(in)  :: ngrid
    real(rk),intent(in)     :: LobWeights(ngrid),LobDerivs(ngrid,ngrid)
    real(rk),intent(inout)  :: vibTmat(ngrid,ngrid),kinmat(ngrid,ngrid)
    real(rk),intent(inout),optional :: kinmat1(ngrid,ngrid)
    integer(ik) :: igrid,jgrid,kgrid
    !
    do igrid =1, ngrid
      !
      vibTmat = 0
      !
      !$omp parallel do private(jgrid,kgrid) shared(kinmat,vibTmat) schedule(dynamic)
      do jgrid = igrid,ngrid
        do kgrid=1,ngrid
          vibTmat(igrid,jgrid) = vibTmat(igrid,jgrid) + (12._rk)*(hstep**2)*(LobWeights(kgrid))*&
                                 LobDerivs(igrid,kgrid)*LobDerivs(jgrid,kgrid)
        enddo
        vibTmat(jgrid,igrid) = vibTmat(igrid,jgrid)
        kinmat(igrid,jgrid) = kinmat(igrid,jgrid) + vibTmat(igrid,jgrid)
        kinmat(jgrid,igrid) = kinmat(igrid,jgrid)
      enddo
      !$omp end parallel do
      !
    enddo
    !
    if (present(kinmat1)) then
      !
      !$omp parallel do private(igrid,jgrid) shared(kinmat1) schedule(dynamic)
      do jgrid = 1,ngrid
        do igrid = 1,ngrid
          kinmat1(igrid,jgrid) = -6.0_rk*(hstep**2)*( sqrt(LobWeights(igrid))*LobDerivs(jgrid,igrid) &
                                                     -sqrt(LobWeights(jgrid))*LobDerivs(igrid,jgrid) )
        enddo
      enddo
      !$omp end parallel do
      !
    endif
    !
  end subroutine Lobatto_kinetic_and_derivative_matrices
  !
  !
  ! Weights c(1:n,0:m) of the finite-difference formulas for the derivatives of the orders 0..m at the point z 
  ! using the values at n arbitrarily spaced points x(1:n): f^(k)(z) ~ sum_j c(j,k) f(x(j)).
  ! B. Fornberg, Math. Comp. 51, 699 (1988); SIAM Review 40, 685 (1998).
  ! For a uniform grid these are the standard (central or one-sided) finite-difference formulas.
  !
  subroutine fornberg_fd_weights(z,x,n,m,c)
    !
    integer(ik),intent(in) :: n,m
    real(rk),intent(in)    :: z,x(n)
    real(rk),intent(out)   :: c(n,0:m)
    integer(ik) :: i,j,k,mn
    real(rk)    :: c1,c2,c3,c4,c5
    !
    c = 0
    c1 = 1.0_rk
    c4 = x(1)-z
    c(1,0) = 1.0_rk
    !
    do i = 2,n
      mn = min(i-1,m)
      c2 = 1.0_rk
      c5 = c4
      c4 = x(i)-z
      do j = 1,i-1
        c3 = x(i)-x(j)
        c2 = c2*c3
        if (j==i-1) then
          do k = mn,1,-1
            c(i,k) = c1*(real(k,rk)*c(i-1,k-1)-c5*c(i-1,k))/c2
          enddo
          c(i,0) = -c1*c5*c(i-1,0)/c2
        endif
        do k = mn,1,-1
          c(j,k) = (c4*c(j,k)-real(k,rk)*c(j,k-1))/c3
        enddo
        c(j,0) = c4*c(j,0)/c3
      enddo
      c1 = c2
    enddo
    !
  end subroutine fornberg_fd_weights
  !
  !
  ! Matrix of the first derivative of a function tabulated on the grid r(1:ngrid): f'(r_i) = sum_j dmat(i,j) f(r_j).
  !
  ! Default (job%omega_derivatives = 'FD'): 9-point finite-difference formulas (2/3-point for ngrid<=15) with the
  !   Fornberg weights for the actual, in general non-uniform (e.g. Lobatto), grid points r(:). On a uniform grid these
  !   coincide with the central/one-sided formulas used previously for the Omega-NACs (Fornberg, Math. Comp. 51, 699 (1988)).
  ! 'SPECTRAL' (LOBATTO only, grid type 6): the derivative of the Lagrange interpolating polynomial through all the
  !   Lobatto points, dmat(i,j) = L_j'(r_i) = sqrt(w_j) u_j'(r_i), i.e. the same polynomial representation as in the
  !   Lobatto DVR (exact for polynomials of degree ngrid-1). It converges very fast for smooth, well-resolved U(r),
  !   but, being global, it spreads the errors of any under-resolved (sharp) features of U(r) over the whole grid.
  !
  subroutine grid_first_derivative_matrix(ngrid,dmat,LobWeights,LobDerivs)
    !
    integer(ik),intent(in) :: ngrid
    real(rk),intent(out)   :: dmat(ngrid,ngrid)
    real(rk),intent(in),optional :: LobWeights(ngrid),LobDerivs(ngrid,ngrid) ! can be provided for the LOBATTO grid
    !
    integer(ik) :: igrid,jgrid,i1,np,alloc
    real(rk)    :: c(9,0:1)
    real(rk),allocatable :: LobAbs_(:),LobWeights_(:),LobDerivs_(:,:)
    !
    dmat = 0
    !
    if (trim(job%omega_derivatives)=="SPECTRAL") then
      !
      if (trim(solution_method)/="LOBATTO".or.grid%nsub/=6) then
        write(out,'(a)') 'Error: DERIVATIVES SPECTRAL (CONTRACTION) requires SOLUTIONMETHOD LOBATTO and the grid type 6'
        stop 'Error: DERIVATIVES SPECTRAL requires SOLUTIONMETHOD LOBATTO and the grid type 6'
      endif
      !
      if (present(LobWeights).and.present(LobDerivs)) then
        !
        do jgrid = 1,ngrid
          dmat(:,jgrid) = sqrt(LobWeights(jgrid))*LobDerivs(jgrid,:)
        enddo
        !
      else
        !
        allocate(LobAbs_(ngrid),LobWeights_(ngrid),LobDerivs_(ngrid,ngrid),stat=alloc)
        call ArrayStart('LobDerivs-dmat',alloc,size(LobDerivs_),kind(LobDerivs_))
        call ArrayStart('LobDerivs-dmat',alloc,size(LobAbs_),kind(LobAbs_))
        call ArrayStart('LobDerivs-dmat',alloc,size(LobWeights_),kind(LobWeights_))
        !
        call LobattoAbsWeights(LobAbs_,LobWeights_,ngrid,grid%rmin,grid%rmax)
        call derLobattoMat(LobDerivs_,ngrid-2,LobAbs_,LobWeights_)
        !
        do jgrid = 1,ngrid
          dmat(:,jgrid) = sqrt(LobWeights_(jgrid))*LobDerivs_(jgrid,:)
        enddo
        !
        deallocate(LobAbs_,LobWeights_,LobDerivs_)
        call ArrayStop('LobDerivs-dmat')
        !
      endif
      !
      return
      !
    endif
    !
    if (ngrid<2) then
      write(out,'(a,i8)') 'grid_first_derivative_matrix error: too few grid points ',ngrid
      stop 'grid_first_derivative_matrix error: too few grid points'
    endif
    !
    do igrid = 1,ngrid
      !
      if (ngrid<=15) then
        !
        ! very small grids: two-point formulas at the ends and the central three-point formula elsewhere
        !
        if (igrid==1) then
          i1 = 1 ; np = 2
        elseif (igrid==ngrid) then
          i1 = ngrid-1 ; np = 2
        else
          i1 = igrid-1 ; np = 3
        endif
        !
      else
        !
        ! 9-point stencils: central, or one-sided close to the grid edges
        !
        np = 9
        if (igrid>=ngrid-4) then
          i1 = igrid-8
        elseif (igrid<=4) then
          i1 = igrid
        else
          i1 = igrid-4
        endif
        !
      endif
      !
      call fornberg_fd_weights(r(igrid),r(i1:i1+np-1),np,1_ik,c(1:np,0:1))
      !
      dmat(igrid,i1:i1+np-1) = c(1:np,1)
      !
    enddo
    !
  end subroutine grid_first_derivative_matrix
  !
  !
  ! Transform the PECs+SOCs+couplings from the input to the Omega representation
  !
  subroutine Transform_Sigma_Lambda_to_Omega_representation(iverbose,sc,Nlambdasigmas_max,Nomega_states,LobWeights,LobDerivs)
    !
    use lapack,only : lapack_syev,lapack_heev,lapack_syevr,MLdiag_ulen_ark
    !
    implicit none
    !
    integer(ik),intent(in) ::iverbose,Nlambdasigmas_max,Nomega_states
    real(rk),intent(in)    :: sc
    real(rk),intent(in),optional :: LobWeights(:),LobDerivs(:,:)  ! Lobatto weights and derivatives (LOBATTO only)
    !
    integer(ik) :: omega_min,omega_max,iomega,jomega
    integer(ik) :: igrid,istate,jstate,imulti,jmulti,ilambda,jlambda,iL2,ieq,nspins
    integer(ik) :: i,j,idiab,ipermute,istate_,jstate_,ilambda_we,jlambda_we,isigma2,isigmav,itau,N_i,N_j
    integer(ik) :: alloc,ngrid,Nlambdasigmas,iso,ibob,ilambda_,jlambda_,ilxly,iLplus_omega_,iomega_count
    integer(ik) :: multi_max,iSplus_omega_,iSR_omega_,ibob_omega_,ip2q_omega_,iq_omega_,iBRot_omega_
    integer(ik) :: imaxcontr,isr,iss,isso,ild,ip2q,iq,ibobrot,iNAC_omega_,iDiab_omega_,iDipole_omega_,iDipole
    !
    real(rk)    :: f_rot,omegai,omegaj,sigmai,sigmaj,spini,spinj,epot,f_l2,sigmai_we,sigmaj_we,spini_,spinj_,q_we,f_centrif
    real(rk)    :: three_j_ref,three_j_,SO,omegai_,omegaj_,f_grid,f_s,b_rot,erot,f_diabatic
    real(rk)    :: sigmai_,sigmaj_,f_t,spin_min,f_sr,f_ss,f_s1,f_s2,f_lo
    real(rk)    :: V1,V2,VD,beta,discr,VD1,VD2,energy_,energy_j
    !
    type(fieldT),pointer      :: field
    !
    real(rk), allocatable :: mat_1(:,:),mat_2(:,:),vect(:,:,:),vector_(:)
    real(rk), allocatable :: omegamat(:,:),omegaenergy(:)
    real(rk), allocatable :: hsave(:,:,:),sigmav_phase(:),sigmav_dev(:),hmax_block(:)
    integer(ik),allocatable :: isigmav_image(:)
    !
    ! sigma_v adaptation of the Omega=0 block
    integer(ik) :: omega0_iomega,omega0_N,omega0_Nplus,omega0_Nminus,omega0_k,omega0_ib,omega0_im,omega0_pass
    real(rk)    :: omega0_eps,omega0_dev,omega0_hmax
    logical     :: omega0_mixed,omega0_pair
    real(rk),allocatable    :: omega0_Q(:,:),omega0_H(:,:),omega0_Hp(:,:),omega0_Ep(:)
    integer(ik),allocatable :: omega0_p(:),omega0_chpar(:)
    real(rk), allocatable :: L_LambdaSigma(:,:)
    integer(ik),allocatable :: iomega_state(:,:),imax_contr(:,:)
    real(rk),allocatable    :: dmat(:,:),dvect(:,:,:)
    real(ark), allocatable :: omegamat_ark(:,:),omegaenergy_ark(:),omegavecs_ark(:,:)
    character(len=130)     :: my_fmt
    !
    ngrid = grid%npoints
    !
    b_rot = aston/amass
    !
    iomega = 0
    omega_min = 10000
    omega_max = -10000
    multi_max = 1
    !
    do istate = 1,nestates
      multi_max = max(poten(istate)%multi,multi_max)
    enddo
    !
    spin_min = 0
    if (mod(nint(2.0_rk*multi_max+1.0_rk),2)==1) spin_min = 0.5
    !
    Nspins = nint(real(multi_max-1,rk)*0.5_rk)
    !
    allocate(L_LambdaSigma(Nomega_states,Nomega_states),stat=alloc)
    call ArrayStart('L_LambdaSigma',alloc,size(L_LambdaSigma),kind(L_LambdaSigma))
    !
    allocate(iomega_state(Nomegas,Nlambdasigmas_max),stat=alloc)
    call ArrayStart('iomega_state',alloc,size(iomega_state),kind(iomega_state))
    !
    iomega_state = 0
    iomega_count = 0
    !
    do iomega=1,Nomegas
      !
      Nlambdasigmas = Omega_grid(iomega)%Nstates
      !
      do i = 1,Nlambdasigmas
        !
        iomega_count = iomega_count + 1
        iomega_state(iomega,i) = iomega_count
        !
      enddo
      !
    enddo
    !
    allocate(mat_1(Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
    call ArrayStart('mat_1',alloc,size(mat_1),kind(mat_1))
    allocate(mat_2(Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
    call ArrayStart('mat_2',alloc,size(mat_2),kind(mat_2))
    !
    ! Vector at the previous step to keep track of the phase of the wavefunctions
    allocate(vect(Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),stat=alloc)
    call ArrayStart('vect',alloc,size(vect),kind(vect))
    !
    ! electronic (Omega-block) matrices at the current grid point, sigma_v images and phases for the -Omega blocks
    allocate(hsave(Nomegas,Nlambdasigmas_max,Nlambdasigmas_max),sigmav_phase(Nlambdasigmas_max),&
             isigmav_image(Nlambdasigmas_max),sigmav_dev(Nomegas),hmax_block(Nomegas),stat=alloc)
    call ArrayStart('hsave',alloc,size(hsave),kind(hsave))
    hsave = 0
    sigmav_dev = 0
    hmax_block = 0
    !
    ! sigma_v adaptation of the Omega=0 block.
    ! sigma_v maps the Omega=0 block onto itself, sigma_v|n> = (-1)^(e_n) |n'>, with n' = (state,-Lambda,-Sigma) and
    ! e_n = -Lambda+S-Sigma (+1 for Sigma- states), the same phase convention as for the -Omega blocks and for the parity
    ! of the Lambda-Sigma basis functions. The electronic Hamiltonian commutes with sigma_v and is block-diagonal in the
    ! sigma_v-adapted basis q_+/- = (|n> +/- (-1)^(e_n)|n'>)/sqrt(2) (q = |n>, with the parity p=(-1)^(e_n), for
    ! Lambda=Sigma=0). If the Omega=0 block contains functions of both parities (e.g. 3Pi_0+/-, 1Sigma+ and 1Sigma-,
    ! 3Sigma+ and 1Sigma+), it is diagonalised separately in the two parity subspaces, so that each Omega=0 channel
    ! has a well defined sigma_v parity p (stored as Omega_grid%qn(i)%iparity = 0 for p=+1 and 1 for p=-1), which
    ! defines the parity (-1)^J p of the corresponding rovibronic basis functions. The channels with p=+1 come first,
    ! followed by those with p=-1 (each group ordered by energy). Previously all Omega=0 channels were assumed to have
    ! the parity (-1)^J, which is wrong for p=-1 channels (e.g. 3Pi_0-, 1Sigma-, 3Sigma+(Sigma=0)).
    !
    omega0_iomega = 0
    do iomega = 1,Nomegas
      if (nint(2.0_rk*Omega_grid(iomega)%omega)==0.and.Omega_grid(iomega)%Nstates>0) omega0_iomega = iomega
    enddo
    !
    omega0_mixed = .false.
    omega0_dev = 0
    omega0_hmax = 0
    omega0_Nplus = 0
    !
    if (omega0_iomega>0) then
      !
      omega0_N = Omega_grid(omega0_iomega)%Nstates
      !
      allocate(omega0_Q(omega0_N,omega0_N),omega0_p(omega0_N),omega0_chpar(omega0_N),stat=alloc)
      call ArrayStart('omega0_Q',alloc,size(omega0_Q),kind(omega0_Q))
      !
      omega0_Q = 0
      omega0_p = 0
      omega0_pair = .false.
      omega0_k = 0
      !
      do omega0_pass = 0,1
        !
        do omega0_ib = 1,omega0_N
          !
          istate  = Omega_grid(omega0_iomega)%basis(omega0_ib)%istate
          ilambda = Omega_grid(omega0_iomega)%basis(omega0_ib)%ilambda
          sigmai  = Omega_grid(omega0_iomega)%basis(omega0_ib)%sigma
          spini   = Omega_grid(omega0_iomega)%basis(omega0_ib)%spin
          !
          ! the sigma_v image (state,-Lambda,-Sigma)
          !
          omega0_im = 0
          do j = 1,omega0_N
            if (Omega_grid(omega0_iomega)%basis(j)%istate==istate.and.&
                Omega_grid(omega0_iomega)%basis(j)%ilambda==-ilambda.and.&
                nint(2.0_rk*(Omega_grid(omega0_iomega)%basis(j)%sigma+sigmai))==0) then
              omega0_im = j
              exit
            endif
          enddo
          !
          if (omega0_im==0) stop 'Error in the Omega-transformation: no sigma_v image in the Omega=0 block'
          !
          itau = -ilambda+nint(spini-sigmai)
          if (ilambda==0.and.poten(istate)%parity%pm==-1) itau = itau+1
          omega0_eps = (-1.0_rk)**itau
          !
          if (omega0_im==omega0_ib) then
            !
            ! Lambda = Sigma = 0: a sigma_v eigenfunction with the parity (-1)^(e_n)
            !
            if ( (omega0_eps>0.0_rk.and.omega0_pass==0).or.(omega0_eps<0.0_rk.and.omega0_pass==1) ) then
              omega0_k = omega0_k + 1
              omega0_Q(omega0_ib,omega0_k) = 1.0_rk
              omega0_p(omega0_k) = omega0_pass
            endif
            !
          elseif (omega0_im>omega0_ib) then
            !
            ! q_+/- = (|n> +/- (-1)^(e_n)|n'>)/sqrt(2)
            !
            omega0_pair = .true.
            omega0_k = omega0_k + 1
            omega0_Q(omega0_ib,omega0_k) = 1.0_rk/sqrt(2.0_rk)
            omega0_Q(omega0_im,omega0_k) = (-1.0_rk)**omega0_pass*omega0_eps/sqrt(2.0_rk)
            omega0_p(omega0_k) = omega0_pass
            !
          endif
          !
        enddo
        !
      enddo
      !
      if (omega0_k/=omega0_N) stop 'Error in the Omega-transformation: sigma_v adaptation of the Omega=0 block failed'
      !
      omega0_Nplus = count(omega0_p==0)
      !
      ! the adapted diagonalisation is only needed if the block contains sigma_v pairs or functions of both parities;
      ! otherwise the original diagonalisation is used and all channels have the common parity of the basis functions
      !
      omega0_mixed = omega0_pair.or.(omega0_Nplus>0.and.omega0_Nplus<omega0_N)
      !
      if (omega0_mixed) then
        omega0_chpar(1:omega0_Nplus) = 0
        omega0_chpar(omega0_Nplus+1:omega0_N) = 1
      else
        omega0_chpar(:) = omega0_p(1)
      endif
      !
    endif
    !
    ! index to keep track of the state of the wavefunctions
    allocate(imax_contr(Nomegas,Nlambdasigmas_max),stat=alloc)
    call ArrayStart('imax_contr',alloc,size(imax_contr),kind(imax_contr))
    !
    allocate(vector_(Nlambdasigmas_max),stat=alloc)
    call ArrayStart('vector_',alloc,size(vector_),kind(vector_))
    !
    ! For each grid point diagonalise the Sigma-Lambda PECs + SOs and transform to the Omega-represenation
    do igrid =1, ngrid
      !
      i = (istate-1)*ngrid + igrid
      !
      if (iverbose>=6) write(out,'("igrid = ",i0)') igrid
      !
      ! the centrifugal factor will be needed for the L**2 term
      !
      f_centrif=b_rot/r(igrid)**2*sc
      !
      L_LambdaSigma = 0
      !
      do iomega=1,Nomegas
        !
        omegai = Omega_grid(iomega)%omega
        !
        Nlambdasigmas = Omega_grid(iomega)%Nstates
        !
        if (Nlambdasigmas==0) cycle
        !
        allocate(omegamat(Nlambdasigmas,Nlambdasigmas),omegaenergy(Nlambdasigmas),stat=alloc)
        if (alloc/=0) stop 'Cannot allocate omegamat and omegaenergy'
        omegamat = 0
        !
        allocate(omegamat_ark(Nlambdasigmas,Nlambdasigmas),omegaenergy_ark(Nlambdasigmas),stat=alloc)
        if (alloc/=0) stop 'Cannot allocate omegamat_ark and omegaenergy_ark'
        omegamat_ark = 0
        !
        allocate(omegavecs_ark(Nlambdasigmas,Nlambdasigmas),stat=alloc)
        if (alloc/=0) stop 'Cannot allocate omegavecs_ark'
        omegavecs_ark = 0
        !
        do i = 1,Nlambdasigmas
          !
          istate  = Omega_grid(iomega)%basis(i)%istate
          sigmai  = Omega_grid(iomega)%basis(i)%sigma
          imulti  = Omega_grid(iomega)%basis(i)%imulti
          ilambda = Omega_grid(iomega)%basis(i)%ilambda
          spini   = Omega_grid(iomega)%basis(i)%spin
          !
          if (omegai/=Omega_grid(iomega)%basis(i)%omega) then
            print*,'something wrong with omegas',omegai,quanta(i)%omega
            stop 'something wrong with omega'
          endif
          !
          epot = poten(istate)%gridvalue(igrid)*sc
          !
          ! Another diagonal term:
          ! The L^2 term (diagonal): (1) L2(R) is used if provided otherwise
          ! an approximate value Lambda*(Lamda+1) is assumed.
          !
          f_l2 = 0 ! real(ilambda*(ilambda+1),rk)*f_rot
          do iL2 = 1,Nl2
            if (L2(iL2)%istate==istate.and.L2(iL2)%jstate==istate) then
              f_l2 = f_centrif*L2(iL2)%gridvalue(igrid)
              exit
            endif
          enddo
          !
          erot = f_l2
          !
          f_rot=f_centrif
          !
          ! BOB centrifugal (rotational) term, i.e. a correction to f_rot
          ! (bobrot is a dimensionless correction to the rotational factor, as in the Lambda-Sigma representation)
          !
          do ibobrot = 1,Nbobrot
            if (bobrot(ibobrot)%istate==istate.and.bobrot(ibobrot)%jstate==istate) then
              field => bobrot(ibobrot)
              f_rot = f_rot + field%gridvalue(igrid)*f_centrif
              exit
            endif
          enddo
          !
          ! rotational diagonal element
          !                                             ! L Lodi -job%diag_L2_fact is either zero or one
          !erot = erot + f_rot*(  - omegai**2 -job%diag_L2_fact*real(ilambda**2,rk)  &
          !         +   spini*(spini+1.0_rk) - sigmai**2 )
          !
          erot = erot + f_rot*(  -job%diag_L2_fact*real(ilambda**2,rk)  &
                      + spini*(spini+1.0_rk) - sigmai**2 )
          !
          ! add the diagonal matrix element to the local spin-rotational matrix hmat
          !
          omegamat(i,i) = epot+erot
          !
          !
          ! Diagonal spin-rotation term
          !
          do isr = 1,Nsr
            if (spinrot(isr)%istate==istate.and.spinrot(isr)%jstate==istate) then
              field => spinrot(isr)
              f_sr = field%gridvalue(igrid)*(sigmai**2-spini*(spini+1.0_rk))*sc
              omegamat(i,i) = omegamat(i,i) + f_sr
              exit
            endif
          enddo
          !
          ! Diagonal spin-spin term
          !
          do iss = 1,Nss
            if (spinspin(iss)%istate==istate.and.spinspin(iss)%jstate==istate) then
              field => spinspin(iss)
              f_ss = field%gridvalue(igrid)*(3.0_rk*sigmai**2-spini*(spini+1.0_rk))*sc
              omegamat(i,i) = omegamat(i,i) + f_ss
              exit
            endif
          enddo
          !
          do j = i,Nlambdasigmas
            !
            jstate  = Omega_grid(iomega)%basis(j)%istate
            sigmaj  = Omega_grid(iomega)%basis(j)%sigma
            jmulti  = Omega_grid(iomega)%basis(j)%imulti
            jlambda = Omega_grid(iomega)%basis(j)%ilambda
            spinj   = Omega_grid(iomega)%basis(j)%spin
            !
            if (omegai/=Omega_grid(iomega)%basis(i)%omega) stop 'something wrong with omega'
            !
            if (iverbose>=6) write(out,'("i,j = ",2(i0,2x) )') i,j
            !
            ! Diabatic non-diagonal contribution  term
            !
            do idiab = 1,Ndiabatic
              if ( ((diabatic(idiab)%istate==istate.and.diabatic(idiab)%jstate==jstate) .or. &
                    (istate/=jstate.and.diabatic(idiab)%istate==jstate.and.diabatic(idiab)%jstate==istate)) .and. &
                   abs(nint(sigmaj-sigmai))==0.and.(ilambda==jlambda).and.nint(spini-spinj)==0 ) then
                field => diabatic(idiab)
                f_diabatic = field%gridvalue(igrid)*sc
                omegamat(i,j) = omegamat(i,j) + f_diabatic
                omegamat(j,i) = omegamat(i,j)
              endif
            enddo
            !
            ! spin-orbit part:
            loop_iso_omega : do iso =1,Nspinorbits
              !
              field => spinorbit(iso)
              !
              ! The selection rules are (Lefebvre-Brion and Field, Eq. (3.4.6)):
              ! Delta J = 0 ; Delta Omega  = 0 ; g<-/->u; e<->f; Sigma+<->Sigma-;
              ! Delta S = 0 or Delta S = 1 ; Delta Lambda = Delta Sigma = 0 or Delta Lambda = - Delta Sigma = +/- 1
              !
              if (nint(spini-spinj)>1 ) cycle
              if ( ilambda==0.and.jlambda==0.and.poten(istate)%parity%pm==poten(jstate)%parity%pm ) cycle
              if ( poten(istate)%parity%gu/=0.and.poten(istate)%parity%gu/=poten(jstate)%parity%gu ) cycle
              !
              do ipermute  = 0,1
                !
                if (ipermute==0) then
                  !
                  istate_ = field%istate ; ilambda_we = field%lambda  ; sigmai_we = field%sigmai ; spini_ = field%spini
                  jstate_ = field%jstate ; jlambda_we = field%lambdaj ; sigmaj_we = field%sigmaj ; spinj_ = field%spinj
                  !
                else  ! permute
                  !
                  jstate_ = field%istate ; jlambda_we = field%lambda  ; sigmaj_we = field%sigmai ; spinj_ = field%spini
                  istate_ = field%jstate ; ilambda_we = field%lambdaj ; sigmai_we = field%sigmaj ; spini_ = field%spinj
                  !
                endif
                !
                ! proceed only if the spins of the field equal the corresponding <i| and |j> spins of the current matrix elements.
                ! otherwise skip it:
                if ( nint(spini_-spini)/=0.or.nint(spinj_-spinj)/=0 ) cycle
                !
                ! however the permutation makes sense only when for non diagonal <State,Lambda,Spin|F|State',Lambda',Spin'>
                ! otherwise it will cause a double counting:
                !
                if (ipermute==1.and.istate_==jstate_.and.ilambda_we==jlambda_we.and.nint(sigmai_we-sigmaj_we)==0.and. &
                    nint(spini_-spinj_)==0) cycle
                !
                ! check if we at the right electronic states
                if( istate/=istate_.or.jstate/=jstate_ ) cycle
                !
                ! We apply the Wigner-Eckart theorem to reconstruct all combinations of <Lamba Sigma |HSO|Lamba Sigma' >
                ! connected with the reference (input) <Lamba Sigma_r |HSO|Lamba Sigma_r' > by this theorem.
                ! Basically, we loop over Sigma (Sigma = -S..S).  The following 3j-symbol for the reference states will
                ! be conidered:
                ! / Si      k  Sj     \    k  = 1
                ! \ -Sigmai q  Sigmaj /    q  = Sigmai - Sigmaj
                !
                ! reference q from Wigner-Eckart
                q_we = sigmai_we-sigmaj_we
                !
                ! We should consider also a permutation <State',Lambda',Spin'|F|State,Lambda,Spin> if this makes a change.
                ! This could be imortant providing that we constrain the i,j indexes to be i<=j (or i>=j).
                ! We also assume that the matrix elements are real!
                !
                ! First of all we can check if the input values are not unphysical and consistent with Wigner-Eckart:
                ! the corresponding three_j should be non-zero:
                three_j_ref = three_j(spini_, 1.0_rk, spinj_, -sigmai_we, q_we, sigmaj_we)
                !
                if (abs(three_j_ref)<small_) then
                  !
                  write(out,"('The Spin-orbit field (J=0) ',2i3,' is incorrect according to Wigner-Eckart, three_j = 0 ')") &
                    field%istate,field%jstate
                  write(out,"('Check S_i, S_j, Sigma_i, Sigma_j =  ',4f9.2)") spini_,spinj_,sigmai_we,sigmaj_we
                  stop "The S_i, S_j, Sigma_i, Sigma_j are inconsistent"
                  !
                end if
                !
                ! Also check the that the SO is consistent with the selection rules for SO
                !
                if ( ilambda_we-jlambda_we+nint(sigmai_we-sigmaj_we)/=0.or.nint(spini_-spinj_)>1.or.&
                    ( ilambda_we==0 .and. jlambda_we==0 .and. &
                     poten(field%istate)%parity%pm==poten(field%jstate)%parity%pm ).or. &
                    ( (ilambda_we-jlambda_we)/=-nint(sigmai_we-sigmaj_we) ).or.&
                    abs(ilambda_we-jlambda_we)>1.or.abs(nint(sigmai_we-sigmaj_we))>1.or. &
                    ( poten(field%istate)%parity%gu/=0.and.&
                     poten(field%istate)%parity%gu/=poten(field%jstate)%parity%gu ) ) then
                  !
                  write(out,"('The quantum numbers of the spin-orbit field (J=0) ',2i3,' are inconsistent" // &
                        " with SO selection rules: ')") field%istate,field%jstate
                  write(out,"('Delta J = 0 ; Delta Omega  = 0 ; g<-/->u; e<-/->f; Sigma+<->Sigma-; " // &
                        "Delta S = 0 or Delta S = 1 ; Delta Lambda = Delta Sigma = 0 " // &
                        "or Delta Lambda = - Delta Sigma = +/- 1')")
                  write(out,"('Check S_i, S_j, Sigma_i, Sigma_j, lambdai, lambdaj =  ',4f9.2,2i4)") &
                    spini_,spinj_,sigmai_we,sigmaj_we,ilambda_we,jlambda_we
                  stop "The S_i, S_j, Sigma_i, Sigma_j lambdai, lambdaj are inconsistent with selection rules"
                  !
                endif
                !
                do isigma2 = -nint(2.0*spini_),nint(2.0*spini_),2
                  !
                  ! Sigmas from Wigner-Eckart
                  sigmai_ = real(isigma2,rk)*0.5
                  sigmaj_ = sigmai_ - q_we
                  !
                  ! three_j for current Sigmas
                  three_j_ = three_j(spini_, 1.0_rk, spinj_, -sigmai_, q_we, sigmaj_)
                  !
                  ! current value of the SO-matrix element from Wigner-Eckart
                  SO = (-1.0_rk)**(sigmai_-sigmai_we)*three_j_/three_j_ref*field%gridvalue(igrid)
                  !
                  ! We should also take into account that Lambda and Sigma can change sign
                  ! since in the input we give only a unique combination of matrix elements, for example
                  ! < 0 0 |  1  1 > is given, but < 0 0 | -1 -1 > is not, assuming that the program will generate the missing
                  ! combinations.
                  !
                  ! In order to recover other combinations we apply the symmetry transformation
                  ! laboratory fixed inversion which is equivalent to the sigmav operation
                  !                    (sigmav= 0 correspond to the unitary transformation)
                  do isigmav = 0,1
                    !
                    ! sigmav is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
                    ! avoid the double counting.
                    if(isigmav==1.and.nint( abs( 2.0*sigmai_ )+ abs( 2.0*sigmaj_ ) )+abs( ilambda_we )+abs( jlambda_we )==0) cycle
                    !
                    ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
                    ilambda_ = ilambda_we*(-1)**isigmav
                    jlambda_ = jlambda_we*(-1)**isigmav
                    sigmai_ = sigmai_*(-1.0_rk)**isigmav
                    sigmaj_ = sigmaj_*(-1.0_rk)**isigmav
                    !
                    omegai_ = sigmai_+real(ilambda_)
                    omegaj_ = sigmaj_+real(jlambda_)
                    !
                    ! Check So selection rules
                    if ( ( ilambda_-jlambda_)/=-nint(sigmai_-sigmaj_).or.abs(sigmai_-sigmaj_)>1.or.omegai_/=omegaj_ ) cycle
                    !
                    ! proceed only if the quantum numbers of the field equal
                    ! to the corresponding <i| and |j> quantum numbers of the basis set. otherwise skip it:
                    if ( nint(sigmai_-sigmai)/=0.or.nint(sigmaj_-sigmaj)/=0.or.ilambda_/=ilambda.or.jlambda_/=jlambda ) cycle
                    !
                    f_t = SO*sc
                    !
                    ! the result of the symmetry transformtaion applied to the <Lambda,Sigma|HSO|Lambda',Sigma'> only
                    if (isigmav==1) then
                      !
                      ! still not everything is clear here: CHECK!
                      !
                      itau = -ilambda_-jlambda_ +nint(spini_-sigmai_)+nint(spinj_-sigmaj_) !+nint(jval-omegai)+(jval-omegaj)
                      !
                      !itau = nint(spini_-sigmai_)+nint(spinj_-sigmaj_) ! +nint(jval-omegai)+(jval-omegaj)
                      !
                      !itau = 0
                      !
                      if (ilambda_==0.and.poten(istate)%parity%pm==-1) itau = itau+1
                      if (jlambda_==0.and.poten(jstate)%parity%pm==-1) itau = itau+1
                      !
                      f_t = f_t*(-1.0_rk)**(itau)
                      !
                    endif
                    !
                    ! double check
                    if ( nint(omegai-omegai_)/=0 .or. nint(omegai-omegaj_)/=0 ) then
                      write(out,'(A,f8.1," or omegaj ",f8.1," do not agree with stored values ",f8.1,1x,f8.1)') &
                        "SO: reconsrtucted omegai", omegai_,omegaj_,omegai
                      stop 'SO: wrongly reconsrtucted omegai or omegaj'
                    endif
                    !
                    ! we might end up in eilther parts of the matrix (upper or lower),
                    ! so it is safer to be general here and
                    ! don't restrict to lower part as we have done above
                    !
                    omegamat(i,j) = omegamat(i,j) + f_t
                    !
                    omegamat(j,i) = omegamat(i,j)
                    !
                    cycle loop_iso_omega
                    !
                  enddo
                enddo
              enddo
            enddo  loop_iso_omega
            !
            ! L*S
            !
            loop_ilxly_omega : do ilxly =1,Nlxly
              !
              field => lxly(ilxly)
              !
              ! Also check that L+ is consistent with the selection rules
              !
              if ( field%istate==field%jstate .or.abs(field%lambda-field%lambdaj)/=1 ) then
                !
                write(out,"('The quantum numbers of the L+/Lx field ',2i3,' are inconsistent" // &
                      " with L+selection rules: ')") field%istate,field%jstate
                write(out,"('Delta Lamda = +/-1')")
                stop "Lx/L+ input is inconsistent with selection rules"
                !
              endif
              !
              ! the field entry in the input gives only one combination of the quantum numbers for
              ! the matrix element <State,Lambda,Spin|F|State',Lambda',Spin'>
              ! LxLy  4 6 ;  lambda  0 1 ; spin   1.0 1.0
              ! we should consider also a permutation <State',Lambda',Spin'|F|State,Lambda,Spin> if this makes a change.
              ! This could be imortant providing that we constrain the i,j indexes to be i<=j (or i>=j)
              ! We also assume that the matrix elements are real!
              !
              do ipermute  = 0,1
                !
                if (ipermute==0) then
                  !
                  istate_ = field%istate ; ilambda_ = field%lambda  ; spini_ = field%spini
                  jstate_ = field%jstate ; jlambda_ = field%lambdaj ; spinj_ = field%spinj
                  !
                else  ! permute
                  !
                  jstate_ = field%istate ; jlambda_ = field%lambda  ; spinj_ = field%spini
                  istate_ = field%jstate ; ilambda_ = field%lambdaj ; spini_ = field%spinj
                  !
                endif
                !
                ! however the permutation makes sense only when for non diagonal <State,Lambda,Spin|F|State',Lambda',Spin'>
                ! otherwise it will cause a double counting:
                !
                if (ipermute==1.and.istate_==jstate_.and.ilambda_==jlambda_.and.nint(spini_-spinj_)==0) cycle
                !
                ! check if we at the right electronic states
                if( istate/=istate_.or.jstate/=jstate_ ) cycle
                !
                ! We should also take into account that Lambda can change sign (only Lambda>0 is given in input)
                ! In order to recover other combinations we apply the symmetry transformation
                ! laboratory fixed inversion which is equivalent to the sigmav operation
                !                    (sigmav= 0 correspond to the unitary transformation)
                do isigmav = 0,1
                  !
                  ! the permutation is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
                  ! avoid the double counting.
                  if( isigmav==1.and. abs( field%lambda ) + abs( field%lambdaj )==0 ) cycle

                  ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
                  ilambda_ = ilambda_*(-1)**isigmav
                  jlambda_ = jlambda_*(-1)**isigmav
                  !
                  ! proceed only if the quantum numbers of the field equal to the corresponding <i| and |j> quantum numbers:
                  if (istate/=istate_.or.jstate_/=jstate.or.ilambda_/=ilambda.or.jlambda_/=jlambda) cycle
                  !
                  ! check the selection rule Delta Lambda = +/1
                  if (abs(ilambda-jlambda)/=1) cycle
                  !
                  ! double check
                  if (spini/=poten(istate)%spini.or.spinj/=poten(jstate)%spini) then
                    write(out,&
                      '("LS: reconstructed spini ",f8.1," or spinj ",f8.1," do not agree with stored values ", &
                               & f8.1,1x,f8.1)') spini,spinj,poten(istate)%spini,poten(jstate)%spini
                    stop 'LS: wrongly reconsrtucted spini or spinj'
                  endif
                  !
                  f_grid  = field%gridvalue(igrid)
                  !
                  ! <Lx> and <Ly> don't depend on Sigma
                  !
                  ! L*S part (spin-electronic coupling)
                  !
                  ! the selection rules are Delta Sigma = - Delta Lambda (Delta Spin = 0)
                  !
                  ! factor to switch between <Sigma+1|S+|Sigma> and <Sigma-1|S-|Sigma>:
                  f_s = real(ilambda-jlambda,rk)
                  !
                  ! the bra-component of Sigma (i.e. sigmaj):
                  sigmaj_ = sigmai+f_s
                  !
                  ! make sure that this sigmaj_ is consistent with the current ket-sigmaj
                  if (nint(2.0_rk*sigmaj_)==nint(2.0*sigmaj)) then
                    !
                    f_t = f_grid*f_rot
                    !
                    ! the result of the symmetry transformation:
                    if (isigmav==1) then
                      !
                      ! we assume that
                      ! sigmav <Lamba|L+|Lambda'> => <-Lamba|L-|-Lambda'> == <Lamba|L+|Lambda'>(-1)^(Lamba+Lambda')
                      ! and <Lamba|L+|Lambda'> is an unique quantity given in the input
                      ! however we don't apply the sigmav transformation to sigma or omega
                      ! since we only need to know how <Lamba|L+/-|Lambda'> transforms in order to relate it to the
                      ! value given in input.
                      !
                      itau = 0
                      !
                      if (ilambda_==0.and.poten(istate)%parity%pm==-1) itau = itau+1
                      if (jlambda_==0.and.poten(jstate)%parity%pm==-1) itau = itau+1
                      !
                      f_t = f_t*(-1.0_rk)**(itau)
                      !
                    endif
                    !
                    ! the matrix element <Sigmai| S+/- |Sigmai+/-1>
                    !
                    f_t = sqrt( (spini-f_s*sigmai)*(spini+f_s*sigmai+1.0_rk) )*f_t
                    !
                    omegamat(i,j) = omegamat(i,j) + f_t
                    omegamat(j,i) = omegamat(i,j)
                    !
                  endif
                  !
                enddo
                !
              enddo
              !
            enddo loop_ilxly_omega
            !
            !
            ! Non-diagonal spin-rotaion term (J-independent part only)
            !
            do isr = 1,Nsr
              !
              ! non-diagonal part
              if (i==j) cycle
              !
              field => spinrot(isr)
              !
              ! Only the part which does not depend on J:
              !
              ! 2. <Sigma,Omega,Lambda|HSR|Sigma+/-1,Omega,Lambda-/+>
              ! with the effective parameter gamma_v including the matrix element <Lambda|L+/-|lambda-/+1>
              if (spinrot(isr)%istate==istate.and.spinrot(isr)%jstate==jstate.and.&
                  abs(nint(sigmaj-sigmai))==1.and.abs(ilambda-jlambda)==1.and.nint(spini-spinj)==0) then
                !
                do ipermute  = 0,1
                  !
                  if (ipermute==0) then
                    !
                    istate_ = field%istate ; ilambda_ = field%lambda
                    jstate_ = field%jstate ; jlambda_ = field%lambdaj
                    !
                  else  ! permute
                    !
                    jstate_ = field%istate ; jlambda_ = field%lambda
                    istate_ = field%jstate ; ilambda_ = field%lambdaj
                    !
                  endif
                  !
                  ! however the permutation makes sense only when for non diagonal <State,Lambda,Spin|F|State',Lambda',Spin'>
                  ! otherwise it will cause a double counting:
                  !
                  if (ipermute==1.and.istate_==jstate_.and.ilambda_==jlambda_) cycle
                  !
                  ! check if we at the right electronic states
                  if( istate/=istate_.or.jstate/=jstate_ ) cycle
                  !
                  ! We should also take into account that Lambda can change sign (only Lambda>0 is given in input)
                  ! In order to recover other combinations we apply the symmetry transformation
                  ! laboratory fixed inversion which is equivalent to the sigmav operation
                  !                    (sigmav= 0 correspond to the unitary transformation)
                  do isigmav = 0,1
                    !
                    ! the permutation is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
                    ! avoid the double counting.
                    if( isigmav==1.and. abs( field%lambda ) + abs( field%lambdaj )==0 ) cycle

                    ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
                    ilambda_ = ilambda_*(-1)**isigmav
                    jlambda_ = jlambda_*(-1)**isigmav
                    !
                    ! proceed only if the quantum numbers of the field equal to the corresponding <i| and |j> quantum numbers:
                    if (ilambda_/=ilambda.or.jlambda_/=jlambda) cycle
                    !
                    !
                    ! double check
                    if (spini/=poten(istate)%spini.or.spinj/=poten(jstate)%spini) then
                      write(out,'("SR: reconstructed spini ",f8.1," or spinj ",f8.1," do not agree with stored values ", &
                                 & f8.1,1x,f8.1)') spini,spinj,poten(istate)%spini,poten(jstate)%spini
                      stop 'SR: wrongly reconsrtucted spini or spinj'
                    endif
                    !
                    f_grid  = field%gridvalue(igrid)*sc
                    !
                    ! <Lx> and <Ly> don't depend on Sigma
                    !
                    ! L*S part of the spin-rotation
                    !
                    ! the selection rules are Delta Sigma = - Delta Lambda (Delta Spin = 0)
                    !
                    ! factor to switch between <Sigma+1|S+|Sigma> and <Sigma-1|S-|Sigma>:
                    f_s = real(ilambda-jlambda,rk)
                    !
                    ! the bra-component of Sigma (i.e. sigmaj):
                    sigmaj_ = sigmai+f_s
                    !
                    ! make sure that this sigmaj_ is consistent with the current ket-sigmaj
                    if (nint(2.0_rk*sigmaj_)==nint(2.0*sigmaj)) then
                      !
                      f_t = f_grid
                      !
                      ! the result of the symmetry transformation:
                      if (isigmav==1) then
                        !
                        ! we assume that
                        ! sigmav <Lamba|L+|Lambda'> => <-Lamba|L-|-Lambda'> == <Lamba|L+|Lambda'>(-1)^(Lamba+Lambda')
                        ! and <Lamba|L+|Lambda'> is an unique quantity given in the input
                        ! however we don't apply the sigmav transformation to sigma or omega
                        ! since we only need to know how <Lamba|L+/-|Lambda'> transforms in order to relate it to the
                        ! value given in input.
                        !
                        itau = 0
                        !
                        if (ilambda_==0.and.poten(istate)%parity%pm==-1) itau = itau+1
                        if (jlambda_==0.and.poten(jstate)%parity%pm==-1) itau = itau+1
                        !
                        f_t = f_t*(-1.0_rk)**(itau)
                        !
                      endif
                      !
                      ! the matrix element <Sigmai| S+/- |Sigmai+/-1>
                      !
                      f_t = sqrt( (spini-f_s*sigmai)*(spini+f_s*sigmai+1.0_rk) )*f_t
                      !
                      !f_t = sqrt( spini*(spini+1.0_rk)-sigmai*(sigmai+f_s)  )*f_t
                      !
                      omegamat(i,j) = omegamat(i,j) + f_t
                      omegamat(j,i) = omegamat(i,j)
                      !
                    endif
                    !
                  enddo
                  !
                enddo
                !
              endif
              !
            enddo
            !
            ! Non-diagonal spin-spin term
            !
            do isso = 1,Nsso
              !
              if (spinspino(isso)%istate==istate.and.spinspino(isso)%jstate==jstate.and.istate==jstate.and.&
                  abs(nint(sigmaj-sigmai))==1.and.(ilambda-jlambda)==nint(sigmaj-sigmai)) then
                !
                field => spinspino(isso)
                !
                f_s = sigmaj-sigmai
                !
                f_t = sqrt( spini*(spini+1.0_rk)-(sigmai+0.5_rk*f_s)*(sigmai    ) )*&
                      sqrt( spini*(spini+1.0_rk)-(sigmai+0.5_rk*f_s)*(sigmai+f_s) )
                !
                f_ss = field%gridvalue(igrid)*f_t*sc
                !
                omegamat(i,j) = omegamat(i,j) + f_ss
                omegamat(j,i) = omegamat(i,j)
                !
              endif
              !
            enddo ! S-S
            !
            !
            ! Non-diagonal lambda-opq doubling, J-independent part
            !
            do ild = 1,Nlambdaopq
              !
              field => lambdaopq(ild)
              !
              ! 1. <Sigma,Omega,Lambda|Lambda-O|Sigma+/-2,Omega,-Lambda>
              if (lambdaopq(ild)%istate==istate.and.lambdaopq(ild)%jstate==jstate.and.istate==jstate.and.&
                  abs(ilambda)==1.and.(ilambda-jlambda)==nint(sigmaj-sigmai).and.abs(nint(sigmaj-sigmai))==2 &
                  .and.(ilambda==-jlambda).and.nint(spini-spinj)==0) then
                !
                f_s2 = sigmai-sigmaj
                f_s1 = sign(1.0_rk,f_s2)
                !
                f_t = sqrt( spini*(spini+1.0_rk)-(sigmaj     )*(sigmaj+f_s1) )*&
                      sqrt( spini*(spini+1.0_rk)-(sigmaj+f_s1)*(sigmaj+f_s2) )
                !
                f_lo = field%gridvalue(igrid)*f_t*sc
                !
                omegamat(i,j) = omegamat(i,j) + f_lo*0.5_rk
                omegamat(j,i) = omegamat(i,j)
                !
              endif
              !
            enddo
            !
          enddo  ! j
        enddo  ! i
        !
        ! keep the electronic matrix (used for the sigma_v consistency check of the -Omega blocks below)
        hsave(iomega,1:Nlambdasigmas,1:Nlambdasigmas) = omegamat(1:Nlambdasigmas,1:Nlambdasigmas)
        !
        !Solve the Sigma-Lambda-State Hamiltonian at each grid point
        !
        !if (iomega==2) then 
        !   !
        !   BRot_omega_obj(1)%gridvalue(igrid) = omegamat(1,1)/sc
        !   BRot_omega_obj(2)%gridvalue(igrid) = omegamat(1,2)/sc
        !   BRot_omega_obj(3)%gridvalue(igrid) = omegamat(2,1)/sc
        !   BRot_omega_obj(4)%gridvalue(igrid) = omegamat(2,2)/sc
        !   !
        !endif
        !
        !call lapack_syev(omegamat,omegaenergy)
        !
        if (iomega==omega0_iomega.and.omega0_mixed) then
          !
          ! sigma_v-adapted diagonalisation of the Omega=0 block (see above): the p=+1 and p=-1 subspaces are
          ! diagonalised separately
          !
          N_i = Nlambdasigmas
          omega0_Nminus = N_i-omega0_Nplus
          !
          allocate(omega0_H(N_i,N_i),stat=alloc)
          if (alloc/=0) stop 'Cannot allocate omega0_H'
          !
          omega0_H = matmul(transpose(omega0_Q),matmul(omegamat,omega0_Q))
          !
          omega0_hmax = max(omega0_hmax,maxval(abs(omega0_H)))
          !
          ! the coupling between the two parity blocks must vanish
          !
          if (omega0_Nplus>0.and.omega0_Nminus>0) then
            omega0_dev = max(omega0_dev,maxval(abs(omega0_H(1:omega0_Nplus,omega0_Nplus+1:N_i))))
          endif
          !
          omegamat = 0
          !
          if (omega0_Nplus>0) then
            !
            allocate(omega0_Hp(omega0_Nplus,omega0_Nplus),omega0_Ep(omega0_Nplus),stat=alloc)
            if (alloc/=0) stop 'Cannot allocate omega0_Hp'
            !
            omega0_Hp = omega0_H(1:omega0_Nplus,1:omega0_Nplus)
            !
            call lapack_syev(omega0_Hp,omega0_Ep)
            !
            omegamat(1:N_i,1:omega0_Nplus) = matmul(omega0_Q(1:N_i,1:omega0_Nplus),omega0_Hp)
            omegaenergy(1:omega0_Nplus) = omega0_Ep
            !
            deallocate(omega0_Hp,omega0_Ep)
            !
          endif
          !
          if (omega0_Nminus>0) then
            !
            allocate(omega0_Hp(omega0_Nminus,omega0_Nminus),omega0_Ep(omega0_Nminus),stat=alloc)
            if (alloc/=0) stop 'Cannot allocate omega0_Hp'
            !
            omega0_Hp = omega0_H(omega0_Nplus+1:N_i,omega0_Nplus+1:N_i)
            !
            call lapack_syev(omega0_Hp,omega0_Ep)
            !
            omegamat(1:N_i,omega0_Nplus+1:N_i) = matmul(omega0_Q(1:N_i,omega0_Nplus+1:N_i),omega0_Hp)
            omegaenergy(omega0_Nplus+1:N_i) = omega0_Ep
            !
            deallocate(omega0_Hp,omega0_Ep)
            !
          endif
          !
          deallocate(omega0_H)
          !
        elseif (Nlambdasigmas==1) then 
          !
          omegaenergy(1) = omegamat(1,1)
          omegamat(1,1) = 1.0_rk
          !
        elseif (Nlambdasigmas==2) then 
          !
          V1 = min(omegamat(1,1),omegamat(2,2))
          V2 = max(omegamat(1,1),omegamat(2,2))
          !
          V1 = omegamat(1,1)
          V2 = omegamat(2,2)
          !          
          VD = omegamat(1,2)
          !
          Discr = V1**2-2.0_rk*V1*V2+V2**2+4.0_rk*VD**2
          !
          VD1=0.5_rk*(V1+V2)-0.5_rk*sqrt(Discr)
          VD2=0.5_rk*(V1+V2)+0.5_rk*sqrt(Discr)
          !
          omegaenergy(1) = min(VD1,VD2)
          omegaenergy(2) = max(VD1,VD2)
          !
          !beta = 0.5_rk*atan(2.0_rk*VD/(V2-V1))
          !
          beta = 0.5_rk*atan2(2.0_rk*VD,(V2-V1))
          !
          !if (omegamat(2,2)>=omegamat(1,1)) then 
            !
            omegamat(1,1) = cos(beta)
            omegamat(2,1) =-sin(beta)
            omegamat(1,2) = sin(beta)
            omegamat(2,2) = cos(beta)
            !
          !else
          !  !
          !  omegamat(1,2) = cos(beta)
          !  omegamat(2,2) =-sin(beta)
          !  omegamat(1,1) = sin(beta)
          !  omegamat(2,1) = cos(beta)
          !  !
          !endif
          !
        elseif (.false.) then
          !
          omegamat_ark = omegamat
          !
          call MLdiag_ulen_ark(Nlambdasigmas,omegamat_ark,omegaenergy_ark,omegavecs_ark)
          !
          omegaenergy = omegaenergy_ark
          omegamat = omegavecs_ark
          !
          ! sorting solution by the energy increase
          !
          do i = 1,Nlambdasigmas
            !
            energy_ = omegaenergy(i)
            !
            do j=i+1,Nlambdasigmas
              !
              energy_j = omegaenergy(j)
              !
              if ( energy_>energy_j ) then
                !
                ! energy
                !
                energy_=energy_j
                omegaenergy(j) = omegaenergy(i)
                omegaenergy(i) = energy_
                !
                vector_(1:Nlambdasigmas) = omegamat(1:Nlambdasigmas,j)
                omegamat(1:Nlambdasigmas,j) = omegamat(1:Nlambdasigmas,i)
                omegamat(1:Nlambdasigmas,i) = vector_(1:Nlambdasigmas)
                !
              endif
              !
            enddo
            !
          enddo          
          !
        else
          !
          call lapack_syev(omegamat,omegaenergy)
          !
        endif
        !
        N_i = Nlambdasigmas
        !
        omega_grid(iomega)%energy(1:N_i,igrid) = omegaenergy/sc
        !
        !
        ! Phases of the eigenvectors (columns of U(r)):
        ! at the first grid point each eigenvector is chosen to have a positive diagonal component;
        ! at all other grid points the phase of each eigenvector is chosen to be consistent with the previous
        ! grid point, i.e. to give a positive overlap <U_i(r_{k-1})|U_i(r_k)>, so that U(r) is a smooth function of r.
        ! This is required for the r-derivatives of U (NACs) and for the consistency of all transformed couplings.
        ! It is equivalent to the previous convention (|U(r)| with the signs of U(r_1)) as long as the components of
        ! U(r) do not change their signs, but is also valid when they do.
        !
        if (igrid==1) then
          !
          do i = 1,N_i
            !
            ! positive diagonal component (or the largest component if the diagonal one vanishes, e.g. for the
            ! sigma_v-adapted Omega=0 channels)
            !
            if (abs(omegamat(i,i))>1.0e-8_rk) then
              if (omegamat(i,i)<0) omegamat(1:N_i,i) = -omegamat(1:N_i,i)
            else
              j = maxloc(abs(omegamat(1:N_i,i)),dim=1)
              if (omegamat(j,i)<0) omegamat(1:N_i,i) = -omegamat(1:N_i,i)
            endif
            !
          enddo
          !
          omega_grid(iomega)%mat(1:N_i,1:N_i) = omegamat(1:N_i,1:N_i)
          !
        else
          !
          do i = 1,N_i
            if (sum(vect(iomega,1:N_i,i)*omegamat(1:N_i,i))<0.0_rk) omegamat(1:N_i,i) = -omegamat(1:N_i,i)
          enddo
          !
        endif
        !
        omega_grid(iomega)%vector(1:N_i,1:N_i,igrid) = omegamat(1:N_i,1:N_i)
        omega_grid(iomega)%Nstates = Nlambdasigmas
        !
        ! keep the vectors to fix the phases at the next grid point
        !
        vect(iomega,1:N_i,1:N_i) = omegamat(1:N_i,1:N_i)
        !
        deallocate(omegamat,omegaenergy)
        deallocate(omegamat_ark,omegaenergy_ark,omegavecs_ark)
        !
      enddo
      !
      ! sigma_v consistency of the -Omega blocks.
      ! The eigenvectors of each -Omega block are defined as the sigma_v images of the eigenvectors of the +Omega block:
      !
      !   U(-Omega)_{n',i} = (-1)^(e_n) U(+Omega)_{n,i},  n' = sigma_v(n) = (state,-Lambda,-Sigma),
      !   e_n = -Lambda+S-Sigma (+1 for Sigma- states),
      !
      ! i.e. with the same phase convention as used for the sigma_v images of the couplings and for the parity of the
      ! Lambda-Sigma basis functions (vib). The channel i of the -Omega block is then the sigma_v image of the channel i
      ! of the +Omega block with a phase common to all channels, as assumed when the parity-adapted combinations are
      ! formed (duo_j0), and all J-independent couplings (e.g. the NACs and DBOC) are identical in the two blocks.
      ! Previously the phases of the -Omega eigenvectors were fixed independently (positive diagonal elements), which
      ! gives wrong parities and couplings between the parity blocks whenever (-1)^(e_n) differs between the states
      ! (e.g. 2Pi + 2Sigma-, 3Pi + 1Pi).
      !
      do iomega=1,Nomegas
        !
        omegai = Omega_grid(iomega)%omega
        N_i = Omega_grid(iomega)%Nstates
        !
        if (omegai>-0.25_rk.or.N_i==0) cycle
        !
        jomega = Nomegas+1-iomega
        !
        if (nint(2.0_rk*(Omega_grid(jomega)%omega+omegai))/=0.or.Omega_grid(jomega)%Nstates/=N_i) then
          write(out,"('Error in the Omega-transformation: inconsistent +/-Omega blocks',2f8.1,2i5)") &
                omegai,Omega_grid(jomega)%omega,N_i,Omega_grid(jomega)%Nstates
          stop 'Error in the Omega-transformation: inconsistent +/-Omega blocks'
        endif
        !
        ! sigma_v images n' -> n and the phases (-1)^(e_n)
        !
        do i = 1,N_i
          !
          istate  = Omega_grid(iomega)%basis(i)%istate
          ilambda = Omega_grid(iomega)%basis(i)%ilambda
          sigmai  = Omega_grid(iomega)%basis(i)%sigma
          !
          isigmav_image(i) = 0
          !
          do j = 1,N_i
            if (Omega_grid(jomega)%basis(j)%istate==istate.and.Omega_grid(jomega)%basis(j)%ilambda==-ilambda.and.&
                nint(2.0_rk*(Omega_grid(jomega)%basis(j)%sigma+sigmai))==0) then
              isigmav_image(i) = j
              exit
            endif
          enddo
          !
          if (isigmav_image(i)==0) then
            write(out,"('Error in the Omega-transformation: no sigma_v image for the basis function ',i4,' of Omega = ',f8.1)") &
                  i,omegai
            stop 'Error in the Omega-transformation: no sigma_v image found'
          endif
          !
          j = isigmav_image(i)
          !
          jstate  = Omega_grid(jomega)%basis(j)%istate
          jlambda = Omega_grid(jomega)%basis(j)%ilambda
          sigmaj  = Omega_grid(jomega)%basis(j)%sigma
          spinj   = Omega_grid(jomega)%basis(j)%spin
          !
          itau = -jlambda+nint(spinj-sigmaj)
          if (jlambda==0.and.poten(jstate)%parity%pm==-1) itau = itau+1
          !
          sigmav_phase(i) = (-1.0_rk)**itau
          !
        enddo
        !
        ! check that the electronic matrices of the two blocks are related by the same sigma_v transformation
        !
        do i = 1,N_i
          do j = 1,N_i
            f_t = hsave(iomega,i,j)-sigmav_phase(i)*sigmav_phase(j)*hsave(jomega,isigmav_image(i),isigmav_image(j))
            sigmav_dev(iomega) = max(sigmav_dev(iomega),abs(f_t))
            hmax_block(iomega) = max(hmax_block(iomega),abs(hsave(iomega,i,j)))
          enddo
        enddo
        !
        do i = 1,N_i
          omega_grid(iomega)%vector(i,1:N_i,igrid) = sigmav_phase(i)*omega_grid(jomega)%vector(isigmav_image(i),1:N_i,igrid)
        enddo
        !
        omega_grid(iomega)%energy(1:N_i,igrid) = omega_grid(jomega)%energy(1:N_i,igrid)
        !
        vect(iomega,1:N_i,1:N_i) = omega_grid(iomega)%vector(1:N_i,1:N_i,igrid)
        !
        if (igrid==1) omega_grid(iomega)%mat(1:N_i,1:N_i) = omega_grid(iomega)%vector(1:N_i,1:N_i,igrid)
        !
      enddo
      !
    enddo
    !
    do iomega=1,Nomegas
      if (sigmav_dev(iomega)>1.0e-8_rk*max(1.0_rk,hmax_block(iomega))) then
        write(out,"(/'Warning: the electronic matrix of the Omega = ',f6.1,' block is not the sigma_v image of the +Omega block,')") &
              Omega_grid(iomega)%omega
        write(out,"('         max deviation = ',es12.4,' (max element ',es12.4,'). Check the sigma_v phases of the couplings.')") &
              sigmav_dev(iomega),hmax_block(iomega)
      endif
    enddo
    !
    if (omega0_mixed.and.omega0_dev>1.0e-8_rk*max(1.0_rk,omega0_hmax)) then
      write(out,"(/'Warning: the electronic matrix of the Omega = 0 block is not sigma_v-symmetric,')")
      write(out,"('         max coupling between the parity blocks = ',es12.4,' (max element ',es12.4,')')") &
            omega0_dev,omega0_hmax
    endif
    !
    deallocate(hsave,sigmav_phase,isigmav_image,sigmav_dev,hmax_block)
    call ArrayStop('hsave')
    !
    ! Now we can use the eigenfunctions to  unitary transform different objects to the Omega representation
    do igrid =1, ngrid
      !
      i = (istate-1)*ngrid + igrid
      !
      ! Compute the L+ matrix elements in the primitive Lambda-Sigma representation
      !
      if (NLPlus_omega/=0) then
        !
        do iomega=1,Nomegas
          !
          omegai = Omega_grid(iomega)%omega
          N_i = Omega_grid(iomega)%Nstates
          !
          do jomega=1,Nomegas
            !
            omegaj = Omega_grid(jomega)%omega
            N_j = Omega_grid(jomega)%Nstates
            !
            if (all(iLplus_omega(iomega,jomega,1:N_i,1:N_j)==0)) cycle
            !
            L_LambdaSigma = 0
            !
            do i = 1,N_i
              !
              istate  = Omega_grid(iomega)%basis(i)%istate
              ilambda = Omega_grid(iomega)%basis(i)%ilambda
              spini   = Omega_grid(iomega)%basis(i)%spin
              sigmai   = Omega_grid(iomega)%basis(i)%sigma
              !
              do j = 1,N_j
                !
                jstate  = Omega_grid(jomega)%basis(j)%istate
                jlambda = Omega_grid(jomega)%basis(j)%ilambda
                spinj   = Omega_grid(jomega)%basis(j)%spin
                sigmaj  = Omega_grid(jomega)%basis(j)%sigma
                !
                ! Lx is always diagonal in sigma and we also restrict to L+ (omegai = omegaj+1)
                !
                if( nint(sigmaj-sigmai)/=0.or.(omegai<omegaj) ) cycle
                !
                ! Lplus/Lminus
                !
                do ilxly =1,Nlxly
                  !
                  field => lxly(ilxly)
                  !
                  ! Also check that L+ is consistent with the selection rules
                  !
                  if ( field%istate==field%jstate .or.abs(field%lambda-field%lambdaj)/=1 ) then
                    !
                    write(out,"('The quantum numbers of the L+/Lx field ',2i3,' are inconsistent" // &
                          " with L+selection rules: ')") field%istate,field%jstate
                    write(out,"('Delta Lamda = +/-1')")
                    stop "Lx/L+ input is inconsistent with selection rules"
                    !
                  endif
                  !
                  ! the field entry in the input gives only one combination of the quantum numbers for
                  ! the matrix element <State,Lambda,Spin|F|State',Lambda',Spin'>
                  ! LxLy  4 6 ;  lambda  0 1 ; spin   1.0 1.0
                  ! we should consider also a permutation <State',Lambda',Spin'|F|State,Lambda,Spin> if this makes a change.
                  !
                  do ipermute  = 0,1
                    !
                    if (ipermute==0) then
                      !
                      istate_ = field%istate ; ilambda_ = field%lambda  ; spini_ = field%spini
                      jstate_ = field%jstate ; jlambda_ = field%lambdaj ; spinj_ = field%spinj
                      !
                    else  ! permute
                      !
                      jstate_ = field%istate ; jlambda_ = field%lambda  ; spinj_ = field%spini
                      istate_ = field%jstate ; ilambda_ = field%lambdaj ; spini_ = field%spinj
                      !
                    endif
                    !
                    ! check if we at the right electronic states
                    if( istate/=istate_.or.jstate/=jstate_ ) cycle
                    !
                    ! We should also take into account that Lambda can change sign (only Lambda>0 is given in input)
                    ! In order to recover other combinations we apply the symmetry transformation
                    ! laboratory fixed inversion which is equivalent to the sigmav operation
                    !                    (sigmav= 0 correspond to the unitary transformation)
                    do isigmav = 0,1
                      !
                      ! the permutation is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
                      ! avoid the double counting.
                      if( isigmav==1.and. abs( field%lambda ) + abs( field%lambdaj )==0 ) cycle

                      ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
                      ilambda_ = ilambda_*(-1)**isigmav
                      jlambda_ = jlambda_*(-1)**isigmav
                      !
                      ! proceed only if the quantum numbers of the field equal to the corresponding <i| and |j> quantum numbers:
                      if (istate/=istate_.or.jstate_/=jstate.or.ilambda_/=ilambda.or.jlambda_/=jlambda) cycle
                      !
                      ! check the selection rule Delta Lambda = +/1
                      if (abs(ilambda-jlambda)/=1) cycle
                      !
                      f_grid  = field%gridvalue(igrid)
                      !
                      ! <Lx> and <Ly> don't depend on Sigma
                      !
                      f_s = real(ilambda-jlambda,rk)
                      !
                      f_t = f_grid
                      !
                      ! the result of the symmetry transformation:
                      if (isigmav==1) then
                        !
                        ! we assume that
                        ! sigmav <Lamba|L+|Lambda'> => <-Lamba|L-|-Lambda'> == <Lamba|L+|Lambda'>(-1)^(Lamba+Lambda')
                        ! and <Lamba|L+|Lambda'> is an unique quantity given in the input
                        ! however we don't apply the sigmav transformation to sigma or omega
                        ! since we only need to know how <Lamba|L+/-|Lambda'> transforms in order to relate it to the
                        ! value given in input.
                        !
                        !itau = ilambda-jlambda+nint(spini-sigmai)+nint(spinj-sigmaj)!-nint(omegai+omegaj)
                        !
                        ! we try to remove also lambda from the sigmav transformation!!
                        !
                        itau = 0
                        !
                        if (ilambda_==0.and.poten(istate)%parity%pm==-1) itau = itau+1
                        if (jlambda_==0.and.poten(jstate)%parity%pm==-1) itau = itau+1
                        !
                        f_t = f_t*(-1.0_rk)**(itau)
                        !
                      endif
                      !
                      L_LambdaSigma(i,j) = f_t
                      !
                    enddo
                    !
                  enddo
                  !
                enddo
                !
              enddo
              !
            enddo
            !
            mat_1(1:N_i,1:N_j) =matmul(L_LambdaSigma(1:N_i,1:N_j),omega_grid(jomega)%vector(1:N_j,1:N_j,igrid))
            mat_2(1:N_i,1:N_j) =matmul(transpose(omega_grid(iomega)%vector(1:N_i,1:N_i,igrid)),mat_1(1:N_i,1:N_j))
            !
            do i = 1,N_i
              do j = 1,N_j
                !
                iLplus_omega_ = iLplus_omega(iomega,jomega,i,j)
                !
                if (iLplus_omega_==0) cycle
                !
                l_omega_obj(iLplus_omega_)%gridvalue(igrid) = mat_2(i,j)
                !
              enddo
            enddo
            !
          enddo
        enddo
        !
      endif
      !
      ! Compute the S+ matrix elements in the primitive Lambda-Sigma representation
      !
      if (NSPlus_omega/=0) then
        !
        iSplus_omega_ = 0 
        !
        do iomega=1,Nomegas
          !
          omegai = Omega_grid(iomega)%omega
          N_i = Omega_grid(iomega)%Nstates
          !
          do jomega=1,Nomegas
            !
            omegaj = Omega_grid(jomega)%omega
            N_j = Omega_grid(jomega)%Nstates
            !
            if (NSplus_omega_each(iomega,jomega)==0) cycle
            !
            L_LambdaSigma = 0
            !
            do i = 1,N_i
              !
              istate  = Omega_grid(iomega)%basis(i)%istate
              ilambda = Omega_grid(iomega)%basis(i)%ilambda
              sigmai  = Omega_grid(iomega)%basis(i)%sigma
              spini   = Omega_grid(iomega)%basis(i)%spin
              !
              do j = 1,N_j
                !
                jstate  = Omega_grid(jomega)%basis(j)%istate
                jlambda = Omega_grid(jomega)%basis(j)%ilambda
                sigmaj  = Omega_grid(jomega)%basis(j)%sigma
                spinj   = Omega_grid(jomega)%basis(j)%spin
                !
                if (spinj/=spini.or.nint(abs(sigmai-sigmaj))/=1) cycle
                !
                !do ispin = 1,Nspins
                  !
                  !spini_ = real(ispin-1,rk)+spin_min
                  !
                  !spinj = spini
                  !
                  !L_LambdaSigma(i,j) = sqrt( (spini-sigmaj)*(spini+sigmaj+1.0_rk) )
                  !
                  if (ilambda/=jlambda) cycle
                  !
                  ! J.S (S-uncoupling) is diagonal in the electronic state, as in the Lambda-Sigma representation
                  ! (issue #29: states with the same S and Lambda were coupled)
                  !
                  if (istate/=jstate) cycle
                  !
                  f_s = sigmaj-sigmai
                  !
                  L_LambdaSigma(i,j) = sqrt( spini*(spini+1.0_rk)-sigmai*(sigmai+f_s) )
                  !
                  ! BOB-rot: the dimensionless correction g(r) to the rotational factor b_rot/r^2 of this state also
                  ! multiplies J.S, as in the Lambda-Sigma representation, where f_rot = <B> + <g B> (issue #28)
                  !
                  do ibobrot = 1,Nbobrot
                    if (bobrot(ibobrot)%istate==istate.and.bobrot(ibobrot)%jstate==istate) then
                      L_LambdaSigma(i,j) = L_LambdaSigma(i,j)*(1.0_rk+bobrot(ibobrot)%gridvalue(igrid))
                      exit
                    endif
                  enddo
                  !
                !enddo
                !
              enddo
            enddo
            !
            mat_1(1:N_i,1:N_j) =matmul(L_LambdaSigma(1:N_i,1:N_j),omega_grid(jomega)%vector(1:N_j,1:N_j,igrid))
            mat_2(1:N_i,1:N_j) =matmul(transpose(omega_grid(iomega)%vector(1:N_i,1:N_i,igrid)),mat_1(1:N_i,1:N_j))
            !
            do i = 1,N_i
              do j = 1,N_j
                !
                iSplus_omega_ = iSplus_omega_ + 1
                !
                S_omega_obj(iSplus_omega_)%gridvalue(igrid) = mat_2(i,j)
                !
              enddo
            enddo
            !
          enddo
        enddo
        !
      endif
      !
      ! Compute the SR (spin-rotation) matrix elements in the primitive Lambda-Sigma representation
      !
      if (NSR_omega/=0) then
        !
        do iomega=1,Nomegas
          !
          omegai = Omega_grid(iomega)%omega
          N_i = Omega_grid(iomega)%Nstates
          !
          do jomega=1,Nomegas
            !
            omegaj = Omega_grid(jomega)%omega
            N_j = Omega_grid(jomega)%Nstates
            !
            if (all(iSR_omega(iomega,jomega,1:N_i,1:N_j)==0)) cycle
            !
            L_LambdaSigma = 0
            !
            do i = 1,N_i
              !
              istate  = Omega_grid(iomega)%basis(i)%istate
              ilambda = Omega_grid(iomega)%basis(i)%ilambda
              spini   = Omega_grid(iomega)%basis(i)%spin
              sigmai   = Omega_grid(iomega)%basis(i)%sigma
              !
              do j = 1,N_j
                !
                jstate  = Omega_grid(jomega)%basis(j)%istate
                jlambda = Omega_grid(jomega)%basis(j)%ilambda
                spinj   = Omega_grid(jomega)%basis(j)%spin
                sigmaj  = Omega_grid(jomega)%basis(j)%sigma
                !
                ! Sx,Sy are always diagonal in Lambda and omegai = omegaj+/-1)
                !
                if( (ilambda-jlambda)/=0.or.abs(nint(omegai-omegaj))/=1 ) cycle
                !
                do iSR =1,NSR
                  !
                  field => spinrot(isr)
                  !
                  ! 1. <Sigma,Omega,Lambda|HSR|Sigma+/-1,Omega+/-1,Lambda>
                  if (spinrot(isr)%istate==istate.and.spinrot(isr)%jstate==jstate.and.istate==jstate.and.&
                      abs(nint(sigmaj-sigmai))==1.and.(ilambda==jlambda).and.nint(spini-spinj)==0) then
                    !
                    f_s = sigmaj-sigmai
                    !
                    f_t = sqrt( spini*(spini+1.0_rk)-sigmai*(sigmai+f_s) )
                    !
                    f_grid  = field%gridvalue(igrid)*f_t
                    !
                    L_LambdaSigma(i,j) = f_grid
                    !
                    !
                  endif
                  !
                enddo
                !
              enddo
              !
            enddo
            !
            mat_1(1:N_i,1:N_j) =matmul(L_LambdaSigma(1:N_i,1:N_j),omega_grid(jomega)%vector(1:N_j,1:N_j,igrid))
            mat_2(1:N_i,1:N_j) =matmul(transpose(omega_grid(iomega)%vector(1:N_i,1:N_i,igrid)),mat_1(1:N_i,1:N_j))
            !
            do i = 1,N_i
              do j = 1,N_j
                !
                iSR_omega_ = iSR_omega(iomega,jomega,i,j)
                !
                if (iSR_omega_==0) cycle
                !
                sr_omega_obj(iSR_omega_)%gridvalue(igrid) = mat_2(i,j)
                !
              enddo
            enddo
            !
          enddo
        enddo
        !
      endif
      !
      !
      ! Compute the BobRot (BOB) matrix elements in the primitive Lambda-Sigma representation
      !
      if (NBOB_omega/=0) then
        !
        do iomega=1,Nomegas
          !
          omegai = Omega_grid(iomega)%omega
          N_i = Omega_grid(iomega)%Nstates
          !
          if (all(iBOB_omega(iomega,1:N_i,1:N_i)==0)) cycle
          !
          L_LambdaSigma = 0
          !
          do i = 1,N_i
            !
            istate  = Omega_grid(iomega)%basis(i)%istate
            ilambda = Omega_grid(iomega)%basis(i)%ilambda
            spini   = Omega_grid(iomega)%basis(i)%spin
            sigmai  = Omega_grid(iomega)%basis(i)%sigma
            !
            do ibob =1,Nbobrot
              !
              field => bobrot(ibob)
              !
              if (field%istate==istate.and.field%jstate==istate) then
                !
                ! dimensionless BOB correction to the rotational factor b_rot/r^2 (applied in duo_j0)
                !
                f_grid  = field%gridvalue(igrid)
                !
                L_LambdaSigma(i,i) = f_grid
                !
                !
              endif
              !
            enddo
            !
          enddo
          !
          mat_1(1:N_i,1:N_i) = matmul(L_LambdaSigma(1:N_i,1:N_i),omega_grid(iomega)%vector(1:N_i,1:N_i,igrid))
          mat_2(1:N_i,1:N_i) = matmul(transpose(omega_grid(iomega)%vector(1:N_i,1:N_i,igrid)),mat_1(1:N_i,1:N_i))
          !
          do i = 1,N_i
            do j = 1,N_i
              !
              iBob_omega_ = iBob_omega(iomega,i,j)
              !
              if (iBob_omega_==0) cycle
              !
              BOB_omega_obj(iBob_omega_)%gridvalue(igrid) = mat_2(i,j)
              !
            enddo
          enddo
          !
        enddo
        !
      endif
      !
      ! Compute the BobRot (BRot) matrix elements in the primitive Lambda-Sigma representation
      !
      if (NBRot_omega/=0) then
        !
        iBRot_omega_ =0
        !
        do iomega=1,Nomegas
          !
          omegai = Omega_grid(iomega)%omega
          N_i = Omega_grid(iomega)%Nstates
          !
          if (all(iBRot_omega(iomega,1:N_i,1:N_i)==0)) cycle
          !
          L_LambdaSigma = 0
          !
          do i = 1,N_i
            !
            L_LambdaSigma(i,i) = 1.0_rk
            !
          enddo
          !
          mat_1(1:N_i,1:N_i) = matmul(L_LambdaSigma(1:N_i,1:N_i),omega_grid(iomega)%vector(1:N_i,1:N_i,igrid))
          mat_2(1:N_i,1:N_i) = matmul(transpose(omega_grid(iomega)%vector(1:N_i,1:N_i,igrid)),mat_1(1:N_i,1:N_i))
          !
          do i = 1,N_i
            do j = 1,N_i
              !do iKin = 1,nestates
              !
              iBRot_omega_ = iBRot_omega_ + 1
              !
              BRot_omega_obj(iBRot_omega_)%gridvalue(igrid) = mat_2(i,j)
              !
              !enddo
            enddo
          enddo
          !
        enddo
        !
      endif
      !
      !
      ! Compute the p2q (lambda-doubling) matrix elements in the primitive Lambda-Sigma representation
      !
      if (Np2q_omega/=0) then
        !
        do iomega=1,Nomegas
          !
          omegai = Omega_grid(iomega)%omega
          N_i = Omega_grid(iomega)%Nstates
          !
          do jomega=1,Nomegas
            !
            omegaj = Omega_grid(jomega)%omega
            N_j = Omega_grid(jomega)%Nstates
            !
            if (all(ip2q_omega(iomega,jomega,1:N_i,1:N_j)==0)) cycle
            !
            L_LambdaSigma = 0
            !
            do i = 1,N_i
              !
              istate   = Omega_grid(iomega)%basis(i)%istate
              ilambda  = Omega_grid(iomega)%basis(i)%ilambda
              spini    = Omega_grid(iomega)%basis(i)%spin
              sigmai   = Omega_grid(iomega)%basis(i)%sigma
              !
              do j = 1,N_j
                !
                jstate  = Omega_grid(jomega)%basis(j)%istate
                jlambda = Omega_grid(jomega)%basis(j)%ilambda
                spinj   = Omega_grid(jomega)%basis(j)%spin
                sigmaj  = Omega_grid(jomega)%basis(j)%sigma
                !
                if( abs(nint(omegai-omegaj))/=1.or.abs(nint(sigmai-sigmaj))/=1 ) cycle
                if( abs(ilambda)/=1.or.abs(jlambda)/=1.or.abs(ilambda-jlambda)/=2 ) cycle
                if (istate/=jstate.or.nint(spini-spinj)/=0.or.nint(sigmaj-sigmai)/=nint(omegai-omegaj) ) cycle
                !
                do ip2q =1,Nlambdap2q
                  !
                  field => lambdap2q(ip2q)
                  !
                  ! <Sigma+/-1,Omega-/+1,Lambda=-/+1|Hp2q|Sigma,Omega,-Lambda>
                  if (field%istate==istate.and.field%jstate==jstate.and.abs(field%lambda)==1) then
                    !
                    f_s = sigmai-sigmaj
                    !
                    f_t = sqrt( spini*(spini+1.0_rk)-sigmaj*(sigmaj+f_s) )
                    !
                    f_grid = field%gridvalue(igrid)*f_t
                    !
                    L_LambdaSigma(i,j) = f_grid
                    !
                    !
                  endif
                  !
                enddo
                !
              enddo
              !
            enddo
            !
            mat_1(1:N_i,1:N_j) =matmul(L_LambdaSigma(1:N_i,1:N_j),omega_grid(jomega)%vector(1:N_j,1:N_j,igrid))
            mat_2(1:N_i,1:N_j) =matmul(transpose(omega_grid(iomega)%vector(1:N_i,1:N_i,igrid)),mat_1(1:N_i,1:N_j))
            !
            do i = 1,N_i
              do j = 1,N_j
                !
                ip2q_omega_ = ip2q_omega(iomega,jomega,i,j)
                !
                if (ip2q_omega_==0) cycle
                !
                p2q_omega_obj(ip2q_omega_)%gridvalue(igrid) = mat_2(i,j)
                !
              enddo
            enddo
            !
          enddo
        enddo
        !
      endif
      !
      ! Compute the q (lambda-doubling) matrix elements in the primitive Lambda-Sigma representation
      !
      if (Nq_omega/=0) then
        !
        do iomega=1,Nomegas
          !
          omegai = Omega_grid(iomega)%omega
          N_i = Omega_grid(iomega)%Nstates
          !
          do jomega=1,Nomegas
            !
            omegaj = Omega_grid(jomega)%omega
            N_j = Omega_grid(jomega)%Nstates
            !
            if (all(iq_omega(iomega,jomega,1:N_i,1:N_j)==0)) cycle
            !
            L_LambdaSigma = 0
            !
            do i = 1,N_i
              !
              istate  = Omega_grid(iomega)%basis(i)%istate
              ilambda = Omega_grid(iomega)%basis(i)%ilambda
              spini   = Omega_grid(iomega)%basis(i)%spin
              sigmai   = Omega_grid(iomega)%basis(i)%sigma
              !
              do j = 1,N_j
                !
                jstate  = Omega_grid(jomega)%basis(j)%istate
                jlambda = Omega_grid(jomega)%basis(j)%ilambda
                spinj   = Omega_grid(jomega)%basis(j)%spin
                sigmaj  = Omega_grid(jomega)%basis(j)%sigma
                !
                if( abs(nint(omegai-omegaj))/=2.or.nint(sigmai-sigmaj)/=0 ) cycle
                if( abs(ilambda)/=1.or.abs(jlambda)/=1.or.abs(ilambda-jlambda)/=2 ) cycle
                if (istate/=jstate.or.(ilambda-jlambda)/=nint(omegai-omegaj).or.nint(spini-spinj)/=0) cycle
                !
                do iq =1,Nlambdaq
                  !
                  field => lambdaq(iq)
                  !
                  ! 1. <Sigma,Omega,Lambda|Lambda-O|Sigma+/-2,Omega,-Lambda>
                  if (field%istate==istate.and.field%jstate==jstate.and.abs(field%lambda)==1) then
                    !
                    f_grid = field%gridvalue(igrid)
                    !
                    L_LambdaSigma(i,j) = f_grid
                    !
                    !
                  endif
                  !
                enddo
                !
              enddo
              !
            enddo
            !
            mat_1(1:N_i,1:N_j) =matmul(L_LambdaSigma(1:N_i,1:N_j),omega_grid(jomega)%vector(1:N_j,1:N_j,igrid))
            mat_2(1:N_i,1:N_j) =matmul(transpose(omega_grid(iomega)%vector(1:N_i,1:N_i,igrid)),mat_1(1:N_i,1:N_j))
            !
            do i = 1,N_i
              do j = 1,N_j
                !
                iq_omega_ = iq_omega(iomega,jomega,i,j)
                !
                if (iq_omega_==0) cycle
                !
                q_omega_obj(iq_omega_)%gridvalue(igrid) = mat_2(i,j)
                !
              enddo
            enddo
            !
          enddo
        enddo
        !
      endif
      !
      ! New Dipole 
      !
      ! Transform Dipole to the Omega-represenation
      if (NDipole_omega/=0) then
        !
        iDipole_omega_ = 0
        !
        do iomega=1,Nomegas
          !
          omegai = Omega_grid(iomega)%omega
          N_i = Omega_grid(iomega)%Nstates
          !
          do jomega=1,Nomegas
            !
            omegaj = Omega_grid(jomega)%omega
            N_j = Omega_grid(jomega)%Nstates
            !
            if (all(iDipole_omega(iomega,jomega,1:N_i,1:N_j)==0)) cycle
            !
            L_LambdaSigma = 0
            !
            do i = 1,N_i
              !
              istate  = Omega_grid(iomega)%basis(i)%istate
              ilambda = Omega_grid(iomega)%basis(i)%ilambda
              spini   = Omega_grid(iomega)%basis(i)%spin
              sigmai   = Omega_grid(iomega)%basis(i)%sigma
              !
              do j = 1,N_j
                !
                jstate  = Omega_grid(jomega)%basis(j)%istate
                jlambda = Omega_grid(jomega)%basis(j)%ilambda
                spinj   = Omega_grid(jomega)%basis(j)%spin
                sigmaj  = Omega_grid(jomega)%basis(j)%sigma
                !
                if( nint(sigmaj-sigmai)/=0 ) cycle
                !
                do iDipole =1,Ndipoles
                  !
                  field => dipoletm(iDipole)
                  !
                  ! Also check that dipole is consistent with the selection rules
                  !
                  if ( abs(field%lambda-field%lambdaj)>1 ) then
                    !
                    write(out,"('The quantum numbers of the Dipole field ',2i3,' are inconsistent" // &
                          " with dipole selection rules: ')") field%istate,field%jstate
                    write(out,"('Delta Lamda = 0,+/-1')")
                    stop "Dipole input is inconsistent with selection rules"
                    !
                  endif
                  !
                  ! we should consider also a permutation <State',Lambda',Spin'|F|State,Lambda,Spin> if this makes a change.
                  !
                  do ipermute  = 0,1
                    !
                    if (ipermute==0) then
                      !
                      istate_ = field%istate ; ilambda_ = field%lambda  ; spini_ = field%spini
                      jstate_ = field%jstate ; jlambda_ = field%lambdaj ; spinj_ = field%spinj
                      !
                    else  ! permute
                      !
                      jstate_ = field%istate ; jlambda_ = field%lambda  ; spinj_ = field%spini
                      istate_ = field%jstate ; ilambda_ = field%lambdaj ; spini_ = field%spinj
                      !
                    endif
                    !
                    ! check if we at the right electronic states
                    if( istate/=istate_.or.jstate/=jstate_ ) cycle
                    !
                    ! We should also take into account that Lambda can change sign (only Lambda>0 is given in input)
                    ! In order to recover other combinations we apply the symmetry transformation
                    ! laboratory fixed inversion which is equivalent to the sigmav operation
                    !                    (sigmav= 0 correspond to the unitary transformation)
                    do isigmav = 0,1
                      !
                      ! the permutation is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
                      ! avoid the double counting.
                      if( isigmav==1.and. abs( field%lambda ) + abs( field%lambdaj )==0 ) cycle

                      ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
                      ilambda_ = ilambda_*(-1)**isigmav
                      jlambda_ = jlambda_*(-1)**isigmav
                      !
                      ! proceed only if the quantum numbers of the field equal to the corresponding <i| and |j> quantum numbers:
                      if (istate/=istate_.or.jstate_/=jstate.or.ilambda_/=ilambda.or.jlambda_/=jlambda) cycle
                      !
                      ! check the selection rule Delta Lambda = +/1
                      if (abs(ilambda-jlambda)>1) cycle
                      !
                      f_grid  = field%gridvalue(igrid)
                      !
                      ! <mux> and <muy> don't depend on Sigma
                      !
                      f_s = real(ilambda-jlambda,rk)
                      !
                      f_t = f_grid
                      !
                      ! the result of the symmetry transformation:
                      if (isigmav==1) then
                        !
                        itau = 0
                        !
                        if (ilambda_==0.and.poten(istate)%parity%pm==-1) itau = itau+1
                        if (jlambda_==0.and.poten(jstate)%parity%pm==-1) itau = itau+1
                        !
                        f_t = f_t*(-1.0_rk)**(itau)
                        !
                      endif
                      !
                      L_LambdaSigma(i,j) = f_t
                      !
                    enddo
                    !
                  enddo
                  !
                enddo
                !
              enddo
              !
            enddo
            !
            mat_1(1:N_i,1:N_j) =matmul(L_LambdaSigma(1:N_i,1:N_j),omega_grid(jomega)%vector(1:N_j,1:N_j,igrid))
            mat_2(1:N_i,1:N_j) =matmul(transpose(omega_grid(iomega)%vector(1:N_i,1:N_i,igrid)),mat_1(1:N_i,1:N_j))
            !
            do i = 1,N_i
              do j = 1,N_j
                !
                iDipole_omega_ = iDipole_omega_ + 1
                !
                Dipole_omega_obj(iDipole_omega_)%gridvalue(igrid) = mat_2(i,j)
                !
              enddo
            enddo
            !
          enddo
        enddo
        !
      endif
      !
    enddo
    !
    !do iomega=1,Nomegas
    !  do i=1,Omega_grid(iomega)%Nstates
    !    do j=1,Omega_grid(iomega)%Nstates
    !      omega_grid(iomega)%vector(i,j,:) = sign(1.0_rk,omega_grid(iomega)%mat(i,j))*omega_grid(iomega)%vector(i,j,:) 
    !    enddo
    !  enddo
    !enddo
    !
    if (iverbose>=4) then
      write(out,"('Vectors: ')")
      !
      write(out,'(6x,"r(Ang)",2x)',advance="no")
      do iomega=1,Nomegas
        omegai = Omega_grid(iomega)%omega
        do i = 1,Omega_grid(iomega)%Nstates
          do j = 1,Omega_grid(iomega)%Nstates
             write(out,'( f8.1,"(",i3,",",i3,")" )',advance="no") omegai,j,i
          enddo
        enddo
      enddo
      !
      write(out,"(a1)",advance="yes") " "
      !
      write(my_fmt, '(A,I0,A)') '(f16.8,', Nomega_states*Nomega_states, '(es17.8))'
      do igrid=1,ngrid
        write(out,my_fmt) r(igrid),( ( ( omega_grid(iomega)%vector(1:Omega_grid(iomega)%Nstates,i,igrid) ),&
                                        i=1,Omega_grid(iomega)%Nstates ),iomega=1,Nomegas)
      enddo
    endif
    !
    ! NACs (derivative couplings) induced by the r-dependence of the Omega-transformation U(r) (eigenvectors stored as
    ! columns of U = omega_grid%vector): A(r) = U^T dU/dr, i.e. A_ij = <i|d/dr|j> (antisymmetric).
    ! The transformed vibrational kinetic energy operator is
    !   U^T [-hbar^2/(2mu) d^2/dr^2] U = -hbar^2/(2mu) [ d^2/dr^2 + (A d/dr + d/dr A) + A^2 ],
    ! where the NAC terms -hbar^2/(2mu) (A d/dr + d/dr A) are stored as the NAC-Omega objects (A_ij for all i/=j)
    ! and the DBOC-like term -hbar^2/(2mu) A^2 = hbar^2/(2mu) A A^T as the Diab-Omega objects
    ! (the diagonal elements and, for more than two states with the same Omega, also the off-diagonal ones).
    ! dU/dr is evaluated with 9-point finite differences on the actual (in general non-uniform, e.g. Lobatto) grid,
    ! or, for the Lobatto grid and on request (CONTRACTION: DERIVATIVES SPECTRAL), by spectral (Lagrange) differentiation.
    !
    if (NNAC_omega>0.or.NDiab_omega>0) then
      !
      allocate(dmat(ngrid,ngrid),stat=alloc)
      call ArrayStart('dmat-omega',alloc,size(dmat),kind(dmat))
      allocate(dvect(Nlambdasigmas_max,Nlambdasigmas_max,ngrid),stat=alloc)
      call ArrayStart('dvect-omega',alloc,size(dvect),kind(dvect))
      !
      if (present(LobWeights).and.present(LobDerivs)) then
        call grid_first_derivative_matrix(ngrid,dmat,LobWeights,LobDerivs)
      else
        call grid_first_derivative_matrix(ngrid,dmat)
      endif
      !
      do iomega=1,Nomegas
        !
        N_i = Omega_grid(iomega)%Nstates
        !
        if (N_i<2) cycle
        !
        ! dU/dr on the grid
        !
        do i = 1,N_i
          do j = 1,N_i
            dvect(i,j,1:ngrid) = matmul(dmat,omega_grid(iomega)%vector(i,j,1:ngrid))
          enddo
        enddo
        !
        do igrid =1, ngrid
          !
          ! A = U^T dU/dr, antisymmetrised to remove the numerical noise (exact for N_i = 2)
          !
          mat_1(1:N_i,1:N_i) = matmul(transpose(omega_grid(iomega)%vector(1:N_i,1:N_i,igrid)),dvect(1:N_i,1:N_i,igrid))
          mat_2(1:N_i,1:N_i) = 0.5_rk*( mat_1(1:N_i,1:N_i)-transpose(mat_1(1:N_i,1:N_i)) )
          !
          do i = 1,N_i
            do j = 1,N_i
              !
              if (i==j) cycle
              !
              iNAC_omega_ = iNAC_omega(iomega,i,j)
              !
              if (iNAC_omega_==0) cycle
              !
              NAC_omega_obj(iNAC_omega_)%gridvalue(igrid) = mat_2(i,j)
              !
            enddo
          enddo
          !
          ! DBOC-like term (A A^T)_ij; the factor hbar^2/(2mu) is b_rot, sc is applied in the Hamiltonian
          !
          mat_1(1:N_i,1:N_i) = matmul(mat_2(1:N_i,1:N_i),transpose(mat_2(1:N_i,1:N_i)))
          !
          do i = 1,N_i
            do j = 1,N_i
              !
              iDiab_omega_ = iDiab_omega(iomega,i,j)
              !
              if (iDiab_omega_==0) cycle
              !
              Diab_omega_obj(iDiab_omega_)%gridvalue(igrid) = mat_1(i,j)*b_rot
              !
            enddo
          enddo
          !
        enddo
        !
      enddo
      !
      deallocate(dmat,dvect)
      call ArrayStop('dmat-omega')
      call ArrayStop('dvect-omega')
      !
    endif
    !
    deallocate(L_LambdaSigma)
    call ArrayStop('L_LambdaSigma')
    !
    deallocate(mat_1,mat_2)
    call ArrayStop('mat_1')
    call ArrayStop('mat_2')
    !
    deallocate(vect)
    call ArrayStop('vect')
    !
    deallocate(imax_contr)
    call ArrayStop('imax_contr')
    !
    deallocate(vector_)
    call ArrayStop('vector_')
    !
    deallocate(iomega_state)
    call ArrayStop('iomega_state')
    !
    do iomega=1,Nomegas
      !
      omegai = Omega_grid(iomega)%omega
      !
      N_i = omega_grid(iomega)%Nstates
      !
      do i = 1,N_i
        !
        ieq =minloc(omega_grid(iomega)%energy(1,:),dim=1)
        !
        imaxcontr = maxloc(omega_grid(iomega)%vector(1:N_i,i,ieq)**2,&
                           dim=1,mask=omega_grid(iomega)%vector(1:N_i,i,ieq)**2.ge.small_)
        !
        Omega_grid(iomega)%qn(i)%istate  = Omega_grid(iomega)%basis(imaxcontr)%istate
        Omega_grid(iomega)%qn(i)%name    = trim(Omega_grid(iomega)%basis(imaxcontr)%name)
        Omega_grid(iomega)%qn(i)%sigma   = Omega_grid(iomega)%basis(imaxcontr)%sigma
        Omega_grid(iomega)%qn(i)%ilambda = Omega_grid(iomega)%basis(imaxcontr)%ilambda
        Omega_grid(iomega)%qn(i)%spin    = Omega_grid(iomega)%basis(imaxcontr)%spin
        Omega_grid(iomega)%qn(i)%omega   = omegai
        Omega_grid(iomega)%qn(i)%ilevel  = Omega_grid(iomega)%basis(imaxcontr)%ilevel
        !
        ! sigma_v parity of the Omega=0 channels (0 for p=+1, 1 for p=-1); not used for Omega/=0
        !
        Omega_grid(iomega)%qn(i)%iparity = 0
        if (iomega==omega0_iomega) Omega_grid(iomega)%qn(i)%iparity = omega0_chpar(i)
        !
      enddo
      !
    enddo
    !
    if (omega0_iomega>0) then
      deallocate(omega0_Q,omega0_p,omega0_chpar)
      call ArrayStop('omega0_Q')
    endif
    !
  end subroutine Transform_Sigma_Lambda_to_Omega_representation  
  
  

  subroutine print_fileds_in_Omega_representation(iverbose,Nomega_states)
    !
    implicit none
    !
    integer(ik),intent(in) :: iverbose,Nomega_states
    !
    integer(ik) :: i,j,igrid,iterm,iomega,jomega,ngrid,icount
    !
    ngrid = grid%npoints
    !
    ! Print PECs
    !
    if (iverbose>=3) then
      !
      write(out,'(/7x,a)') "PECS in the Omega representation"
      write(out,'(7x,a)') "#  #    Omega Lambda  Sigma  State"
      !
      icount=0 
      do iomega=1,Nomegas
        do i=1,Omega_grid(iomega)%Nstates
          icount=icount+1
          write(out,'(4x,i4,1x,i2,1x,f8.1,1x,1x,i3,1x,f8.1,1x,a)') icount,i,&
            Omega_grid(iomega)%omega,Omega_grid(iomega)%qn(i)%ilambda,&
            Omega_grid(iomega)%qn(i)%sigma,trim(Omega_grid(iomega)%qn(i)%name)
        enddo
      enddo
      !
      write(my_fmt, '(A,I0,A)') '("            r(Ang)",', Nomega_states, '(i22))'
      write(out,my_fmt) (i,i=1,Nomega_states)
      !
      write(my_fmt, '(A,I0,A)') '(f18.8,', Nomega_states, '(es22.8))'
      do igrid=1,ngrid
        write(out,my_fmt) &
          r(igrid),((omega_grid(iomega)%energy(j,igrid),j=1,Omega_grid(iomega)%Nstates),iomega=1,Nomegas)
      enddo
      !
      ! Print EAMC L+ in Omega
      !
      if (NLplus_omega>0) then
        !
        write(out,'(/9x,a)') "L+ in the Omega representation"
        write(out,'(9x,a)') "#    Omega State Lambda Sigma <->Omega State Lambda Sigma"
        !
        do iterm=1,NLplus_omega
          !
          i = L_omega_obj(iterm)%ilevel
          j = L_omega_obj(iterm)%jlevel
          iomega = L_omega_obj(iterm)%iomega
          jomega = L_omega_obj(iterm)%jomega
          !
          write(out,'(7x,i4,1x,f8.1,1x,i2,1x,i4,1x,f8.1,3x,f8.1,1x,i2,1x,i4,1x,f8.1)') iterm,&
            L_omega_obj(iterm)%omegai,&
            Omega_grid(iomega)%qn(i)%istate,Omega_grid(iomega)%qn(i)%ilambda,Omega_grid(iomega)%qn(i)%sigma ,&
            L_omega_obj(iterm)%omegaj,&
            Omega_grid(jomega)%qn(j)%istate,Omega_grid(jomega)%qn(j)%ilambda,Omega_grid(jomega)%qn(j)%sigma
        enddo
        !
        write(my_fmt, '(A,I0,A)') '("            r(Ang)",', NLplus_omega, '(i22))'
        write(out,my_fmt) (i,i=1,NLplus_omega)
        !
        write(my_fmt, '(A,I0,A)') '(f18.8,', NLplus_omega, '(es22.8))'
        do igrid=1,ngrid
          write(out,my_fmt) r(igrid),(L_omega_obj(iterm)%gridvalue(igrid),iterm=1,NLplus_omega)
        enddo
        !
      endif
      !
      ! Print Spin vector S = (S+,S-) in Omega
      !
      if (NSplus_omega>0) then
        !
        write(out,'(/10x,a)') "S = (S+,S-) in the Omega representation"
        write(out,'(10x,a)') "#   i Omega State Lambda Sigma <-> j Omega State Lambda Sigma"

        do iterm=1,NSplus_omega
          !
          i = S_omega_obj(iterm)%ilevel
          j = S_omega_obj(iterm)%jlevel
          iomega = S_omega_obj(iterm)%iomega
          jomega = S_omega_obj(iterm)%jomega
          !
          write(out,'(7x,2i4,1x,f8.1,1x,i2,1x,i4,1x,f8.1,3x,i4,f8.1,1x,i2,1x,i4,1x,f8.1)') iterm,&
            i,S_omega_obj(iterm)%omegai,&
            Omega_grid(iomega)%qn(i)%istate,Omega_grid(iomega)%qn(i)%ilambda,Omega_grid(iomega)%qn(i)%sigma ,&
            j,S_omega_obj(iterm)%omegaj,&
            Omega_grid(jomega)%qn(j)%istate,Omega_grid(jomega)%qn(j)%ilambda,Omega_grid(jomega)%qn(j)%sigma
        enddo
        !
        write(my_fmt, '(A,I0,A)') '("            r(Ang)",', NSplus_omega, '(i22))'
        write(out,my_fmt) (i,i=1,NSplus_omega)
        !
        write(my_fmt, '(A,I0,A)') '(f18.8,', NSplus_omega, '(es22.8))'
        do igrid=1,ngrid
          write(out,my_fmt) r(igrid),(S_omega_obj(iterm)%gridvalue(igrid),iterm=1,NSplus_omega)
        enddo
        !
      endif
      !
      ! Print spint-rotation in Omega
      !
      if (NSR_omega>0) then
        !
        write(out,'(/10x,a)') "Spin-rotation in the Omega representation"
        write(out,'(10x,a)') "#    Omega State Lambda Sigma <->Omega State Lambda Sigma"

        do iterm=1,NSR_omega
          !
          i = sr_omega_obj(iterm)%ilevel
          j = sr_omega_obj(iterm)%jlevel
          iomega = sr_omega_obj(iterm)%iomega
          jomega = sr_omega_obj(iterm)%jomega
          !
          write(out,'(7x,i4,1x,f8.1,1x,i2,1x,i4,1x,f8.1,3x,f8.1,1x,i2,1x,i4,1x,f8.1)') iterm,&
            sr_omega_obj(iterm)%omegai,&
            Omega_grid(iomega)%qn(i)%istate,Omega_grid(iomega)%qn(i)%ilambda,Omega_grid(iomega)%qn(i)%sigma,&
            sr_omega_obj(iterm)%omegaj,&
            Omega_grid(jomega)%qn(j)%istate,Omega_grid(jomega)%qn(j)%ilambda,Omega_grid(jomega)%qn(j)%sigma
        enddo
        !
        write(my_fmt, '(A,I0,A)') '("            r(Ang)",', NSR_omega, '(i22))'
        write(out,my_fmt) (i,i=1,NSR_omega)
        !
        write(my_fmt, '(A,I0,A)') '(f18.8,', NSR_omega, '(es22.8))'
        do igrid=1,ngrid
          write(out,my_fmt) r(igrid),(sr_omega_obj(iterm)%gridvalue(igrid),iterm=1,NSR_omega)
        enddo
        !
      endif
      !
      ! Print Bob-rot in Omega
      !
      if (NBob_omega>0) then
        !
        write(out,'(/10x,a)') "Bob-rotation in the Omega representation"
        write(out,'(10x,a)') "#    Omega State Lambda Sigma State Lambda Sigma"

        do iterm=1,NBob_omega
          !
          i = bob_omega_obj(iterm)%ilevel
          j = bob_omega_obj(iterm)%jlevel
          iomega = bob_omega_obj(iterm)%iomega
          !
          write(out,'(7x,i4,1x,f8.1,1x,i2,1x,i4,1x,f8.1,3x,i2,1x,i4,1x,f8.1,1x)') iterm,&
            bob_omega_obj(iterm)%omegai,&
            Omega_grid(iomega)%qn(i)%istate,Omega_grid(iomega)%qn(i)%ilambda,Omega_grid(iomega)%qn(i)%sigma ,&
            Omega_grid(jomega)%qn(j)%istate,Omega_grid(jomega)%qn(j)%ilambda,Omega_grid(jomega)%qn(j)%sigma
        enddo
        !
        write(my_fmt, '(A,I0,A)') '("            r(Ang)",', NBob_omega, '(i22))'
        write(out,my_fmt) (i,i=1,NBob_omega)
        !
        write(my_fmt, '(A,I0,A)') '(f18.8,', NBob_omega, '(es22.8))'
        do igrid=1,ngrid
          write(out,my_fmt) r(igrid),(bob_omega_obj(iterm)%gridvalue(igrid),iterm=1,NBob_omega)
        enddo
        !
      endif
      !
      ! Print lambda-doubling-p2q in Omega
      !
      if (Np2q_omega>0) then
        !
        write(out,'(/10x,a)') "Lambda-doubling for Pi p2q in the Omega representation"
        write(out,'(10x,a)') "#    Omega State Lambda Sigma <->Omega State Lambda Sigma"
        !
        do iterm=1,Np2q_omega
          !
          i = p2q_omega_obj(iterm)%ilevel
          j = p2q_omega_obj(iterm)%jlevel
          iomega = p2q_omega_obj(iterm)%iomega
          jomega = p2q_omega_obj(iterm)%jomega
          !
          write(out,'(7x,i4,1x,f8.1,1x,i2,1x,i4,1x,f8.1,3x,f8.1,1x,i2,1x,i4,1x,f8.1)') iterm,&
            p2q_omega_obj(iterm)%omegai,&
            Omega_grid(iomega)%qn(i)%istate,Omega_grid(iomega)%qn(i)%ilambda,Omega_grid(iomega)%qn(i)%sigma,&
            p2q_omega_obj(iterm)%omegaj,&
            Omega_grid(jomega)%qn(j)%istate,Omega_grid(jomega)%qn(j)%ilambda,Omega_grid(jomega)%qn(j)%sigma
        enddo
        !
        write(my_fmt, '(A,I0,A)') '("            r(Ang)",', Np2q_omega, '(i22))'
        write(out,my_fmt) (i,i=1,Np2q_omega)
        !
        write(my_fmt, '(A,I0,A)') '(f18.8,', Np2q_omega, '(es22.8))'
        do igrid=1,ngrid
          write(out,my_fmt) r(igrid),(p2q_omega_obj(iterm)%gridvalue(igrid),iterm=1,Np2q_omega)
        enddo
        !
      endif
      !
      ! Print lambda-doubling-q in Omega
      !
      if (Nq_omega>0) then
        !
        write(out,'(/10x,a)') "Lambda-doubling for Pi q in the Omega representation"
        write(out,'(10x,a)') "#    Omega State Lambda Sigma <->Omega State Lambda Sigma"

        do iterm=1,Nq_omega
          !
          i = q_omega_obj(iterm)%ilevel
          j = q_omega_obj(iterm)%jlevel
          iomega = q_omega_obj(iterm)%iomega
          jomega = q_omega_obj(iterm)%jomega
          !
          write(out,'(7x,i4,1x,f8.1,1x,i2,1x,i4,1x,f8.1,3x,f8.1,1x,i2,1x,i4,1x,f8.1)') iterm,&
            q_omega_obj(iterm)%omegai,&
            Omega_grid(iomega)%qn(i)%istate,Omega_grid(iomega)%qn(i)%ilambda,Omega_grid(iomega)%qn(i)%sigma,&
            q_omega_obj(iterm)%omegaj,&
            Omega_grid(jomega)%qn(j)%istate,Omega_grid(jomega)%qn(j)%ilambda,Omega_grid(jomega)%qn(j)%sigma
        enddo
        !
        write(my_fmt, '(A,I0,A)') '("            r(Ang)",', Nq_omega, '(i22))'
        write(out,my_fmt) (i,i=1,Nq_omega)
        !
        write(my_fmt, '(A,I0,A)') '(f18.8,', Nq_omega, '(es22.8))'
        do igrid=1,ngrid
          write(out,my_fmt) r(igrid),(q_omega_obj(iterm)%gridvalue(igrid),iterm=1,Nq_omega)
        enddo
        !
      endif
      !
      ! Print Dipole in Omega
      !
      if (NDipole_omega>0) then
        !
        write(out,'(/10x,a)') "Dipole in the Omega representation"
        write(out,'(10x,a)') "#    Omega State Lambda Sigma   Omega  State Lambda Sigma"

        do iterm=1,NDipole_omega
          !
          i = Dipole_omega_obj(iterm)%ilevel
          j = Dipole_omega_obj(iterm)%jlevel
          iomega = Dipole_omega_obj(iterm)%iomega
          jomega = Dipole_omega_obj(iterm)%jomega
          !
          write(out,'(7x,i4,1x,f8.1,1x,i2,1x,i4,1x,f8.1,3x,f8.1,1x,i2,1x,i4,1x,f8.1,1x)') iterm,&
            Dipole_omega_obj(iterm)%omegai,&
            Omega_grid(iomega)%qn(i)%istate,Omega_grid(iomega)%qn(i)%ilambda,Omega_grid(iomega)%qn(i)%sigma ,&
            Dipole_omega_obj(iterm)%omegaj,&
            Omega_grid(jomega)%qn(j)%istate,Omega_grid(jomega)%qn(j)%ilambda,Omega_grid(jomega)%qn(j)%sigma
        enddo
        !
        write(my_fmt, '(A,I0,A)') '("            r(Ang)",', NDipole_omega, '(i22))'
        write(out,my_fmt) (i,i=1,NDipole_omega)
        !
        write(my_fmt, '(A,I0,A)') '(f18.8,', NDipole_omega, '(es22.8))'
        do igrid=1,ngrid
          write(out,my_fmt) r(igrid),(Dipole_omega_obj(iterm)%gridvalue(igrid),iterm=1,NDipole_omega)
        enddo
        !
      endif
      !
      ! Print spint-rotation in Omega
      !
      if (NNAC_omega>0) then
        !
        write(out,'(/10x,a)') "NAC in the Omega representation"
        write(out,'(10x,a)') "#    Omega State Lambda Sigma <->Omega State Lambda Sigma"

        do iterm=1,NNAC_omega
          !
          i = NAC_omega_obj(iterm)%ilevel
          j = NAC_omega_obj(iterm)%jlevel
          iomega = NAC_omega_obj(iterm)%iomega
          jomega = NAC_omega_obj(iterm)%jomega
          !
          write(out,'(7x,i4,1x,f8.1,1x,i2,1x,i4,1x,f8.1,3x,f8.1,1x,i2,1x,i4,1x,f8.1)') iterm,&
            NAC_omega_obj(iterm)%omegai,&
            Omega_grid(iomega)%qn(i)%istate,Omega_grid(iomega)%qn(i)%ilambda,Omega_grid(iomega)%qn(i)%sigma,&
            NAC_omega_obj(iterm)%omegaj,&
            Omega_grid(jomega)%qn(j)%istate,Omega_grid(jomega)%qn(j)%ilambda,Omega_grid(jomega)%qn(j)%sigma
        enddo
        !
        write(my_fmt, '(A,I0,A)') '("            r(Ang)",', NNAC_omega, '(i22))'
        write(out,my_fmt) (i,i=1,NNAC_omega)
        !
        write(my_fmt, '(A,I0,A)') '(f18.8,', NNAC_omega, '(es22.8))'
        do igrid=1,ngrid
          write(out,my_fmt) r(igrid),(NAC_omega_obj(iterm)%gridvalue(igrid),iterm=1,NNAC_omega)
        enddo
        !
      endif
      !
      ! Print spint-rotation in Omega
      !
      if (NDiab_omega>0) then
        !
        write(out,'(/10x,a)') "Diabatic (DBOC-like, hbar^2/2mu A A^T) in the Omega representation"
        write(out,'(10x,a)') "#    Omega State Lambda Sigma <->Omega State Lambda Sigma"

        do iterm=1,NDiab_omega
          !
          i = Diab_omega_obj(iterm)%ilevel
          j = Diab_omega_obj(iterm)%jlevel
          iomega = Diab_omega_obj(iterm)%iomega
          jomega = Diab_omega_obj(iterm)%jomega
          !
          write(out,'(7x,i4,1x,f8.1,1x,i2,1x,i4,1x,f8.1,3x,f8.1,1x,i2,1x,i4,1x,f8.1)') iterm,&
            Diab_omega_obj(iterm)%omegai,&
            Omega_grid(iomega)%qn(i)%istate,Omega_grid(iomega)%qn(i)%ilambda,Omega_grid(iomega)%qn(i)%sigma,&
            Diab_omega_obj(iterm)%omegaj,&
            Omega_grid(jomega)%qn(j)%istate,Omega_grid(jomega)%qn(j)%ilambda,Omega_grid(jomega)%qn(j)%sigma
        enddo
        !
        write(my_fmt, '(A,I0,A)') '("            r(Ang)",', NDiab_omega, '(i22))'
        write(out,my_fmt) (i,i=1,NDiab_omega)
        !
        write(my_fmt, '(A,I0,A)') '(f18.8,', NDiab_omega, '(es22.8))'
        do igrid=1,ngrid
          write(out,my_fmt) r(igrid),(Diab_omega_obj(iterm)%gridvalue(igrid),iterm=1,NDiab_omega)
        enddo
        !
      endif
      !
    endif
    !
    if (iverbose>=3) write(out,'("...done!")')
    !
  end subroutine print_fileds_in_Omega_representation

  subroutine Solve_vibrational_problem_for_Omega_states(iverbose,ngrid,Nomega_states,sc,totalroots,&
                                                        icontrvib,contrenergy,contracted)
    !
    use lapack
    !
    implicit none
    !
    integer(ik),intent(in) :: iverbose,Nomega_states,ngrid
    !type(Omega_gridT),intent(in) :: omega_grid(Nomegas)
    real(rk),intent(in)       :: sc
    integer(ik),intent(out)   :: totalroots
    type(contract_solT),intent(inout) :: contracted(Nomegas)
    type(quantaT),intent(out) :: icontrvib(ngrid*Nomega_states)
    real(rk),intent(out)      :: contrenergy(ngrid*Nomega_states)
    !
    integer(ik) :: alloc,iomega,jomega,ilevel,jlevel,Nlambdasigmas,igrid,jgrid,Nroots,i,j,istate,u1
    integer(ik) :: Ndimen,ielem,jelem,imaxcontr
    real(rk)    :: omega,b_rot,epot,energy_,omegai,omegaj
    real(rk)    :: psipsi_t,energy_j,f_nac
    real(rk),allocatable    :: vibmat(:,:),vibener(:),Kinmat(:,:),kinmat1(:,:)
    character(len=1)        :: rng,jobz
    real(rk)                :: vrange(2)
    integer(ik)             :: irange(2),iterm,Nstates,iroot
    type(quantaT)           :: icontrvib_
    type(fieldT),pointer    :: field
    integer                 :: vibstates(Nestates,Nomegas),vibmax_omega(Nestates,Nomegas)
    !
    !
    if (trim(solution_method)=="LOBATTO".or.grid%nsub == 6) then
      write(out,"('The LOBATTO is currently not working for the OMEGA representation')")
      stop 'The LOBATTO is currently not working for the OMEGA representation'
    endif
    !
    ! map the vbax limits to omegas from states
    !
    vibmax_omega = maxval(job%vibmax(:))
    !
    b_rot = aston/amass
    !
    totalroots = 0
    !
    allocate(kinmat(Ngrid,Ngrid),kinmat1(Ngrid,Ngrid),stat=alloc)
    call ArrayStart('kinmat',alloc,size(kinmat),kind(kinmat))
    call ArrayStart('kinmat1',alloc,2_ik*size(kinmat1),kind(kinmat1))
    !
    call kinetic_energy_grid_points(ngrid,kinmat,kinmat1)
    !
    do iomega=1,Nomegas
      !
      omega  = Omega_grid(iomega)%omega
      !
      if (omega<0) cycle
      !
      if (iverbose>=4) call TimerStart('Build vibrational Hamiltonian')
      !
      Nlambdasigmas = omega_grid(iomega)%Nstates
      Ndimen = Nlambdasigmas*ngrid
      !
      allocate(vibmat(Ndimen,Ndimen),vibener(Ndimen),stat=alloc)
      call ArrayStart('vibmat',alloc,size(vibmat),kind(vibmat))
      call ArrayStart('vibener',alloc,size(vibener),kind(vibmat))
      !
      vibmat = 0
      !
      do ilevel = 1,Nlambdasigmas
        !
        !omega  = Omega_grid(iomega)%basis(ilevel)%omega
        !
        if (iverbose>=6) write(out,'("ilevel = ",i0)') ilevel
        !
        do igrid =1, ngrid
         !
         ielem = (ilevel-1)*ngrid+igrid
         !
         do jgrid =1,ngrid
            !
            jelem = (ilevel-1)*ngrid+jgrid
            !
            vibmat(ielem,jelem) = kinmat(igrid,jgrid)
            !
         enddo
        enddo
        !
        !omp parallel do private(igrid,epot,ielem) shared(vibmat) schedule(guided)
        do igrid =1, ngrid
          !
          if (iverbose>=6) write(out,'("igrid = ",i0)') igrid
          !
          ! the centrifugal factor will be needed for the L**2 term
          !
          !f_rot=b_rot/r(igrid)**2*sc
          !
          ! the diagonal term with the potential function
          !
          epot = omega_grid(iomega)%energy(ilevel,igrid)*sc
          !
          !call kinetic_energy_grid_points(ngrid,igrid,vibmat)
          !
          ielem = (ilevel-1)*ngrid+igrid
          !
          ! the diagonal matrix element will include PEC +L**2 as well as the vibrational kinetic contributions.
          vibmat(ielem,ielem) = vibmat(ielem,ielem) + epot
          !
        enddo
        !omp end parallel do
        !
      enddo
      !
      do igrid =1, ngrid
         !
         do jgrid =1,ngrid
            !
            do iterm = 1,NNAC_omega
              !
              field => NAC_omega_obj(iterm)
              !
              omegai = field%omegai
              omegaj = field%omegaj
              ilevel = field%ilevel
              jlevel = field%jlevel
              !
              if (nint(omegai-omega)/=0.or.nint(omegaj-omega)/=0) cycle
              !
              if (ilevel==jlevel) cycle
              !
              ielem = (ilevel-1)*ngrid+igrid
              !
              jelem = (jlevel-1)*ngrid+jgrid
              !
              if (jelem>=ielem) cycle
              !
              f_nac = field%gridvalue(igrid)*kinmat1(igrid,jgrid)-field%gridvalue(jgrid)*kinmat1(jgrid,igrid)
              !
              vibmat(ielem,jelem) =  vibmat(ielem,jelem) + f_nac
              !
              vibmat(jelem,ielem) = vibmat(ielem,jelem)
              !
            enddo  
            !
         enddo
         !
         do iterm = 1,NDiab_omega
           !
           field => Diab_omega_obj(iterm)
           !
           omegai = field%omegai
           omegaj = field%omegaj
           ilevel = field%ilevel
           jlevel = field%jlevel
           !
           if (nint(omegai-omega)/=0.or.nint(omegaj-omega)/=0) cycle
           !
           ielem = (ilevel-1)*ngrid+igrid
           !
           if (ilevel/=jlevel) cycle
           !
           vibmat(ielem,ielem) = vibmat(ielem,ielem) + field%gridvalue(igrid)*sc
           !
         enddo
         !
      enddo
      !
      if (iverbose>=4) call TimerStop('Build vibrational Hamiltonian')
      !
      istate = Omega_grid(iomega)%basis(1)%istate
      !
      if (job%vibmax(istate)>0) then !Ndimen/2  
        !
        call lapack_syev(vibmat,vibener)
        !
        Nroots = Ndimen
        !
        ! we need only these many roots
        !Nroots = min(Ndimen,job%vibmax(istate))*Nlambdasigmas
        !
        !if (nint(omega*2.0)/=0) Nroots = 2.0_rk*Nroots
        !
        ! or as many as below job%upper_ener if required by the input
        !if ((job%vibenermax(istate))<safe_max) then
        !  nroots = maxloc(vibener(:)-vibener(1),dim=1,mask=vibener(:).le.job%vibenermax(istate)*sc)
        !endif
        !
      else
        !
        ! some diagonalizers needs the following parameters to be defined
        !
        ! diagonalize the vibrational hamiltonian using the DSYEVR routine from LAPACK
        ! DSYEVR computes selected eigenvalues and, optionally, eigenvectors of a real n by n symmetric matrix A.
        ! The matrix is first reduced to tridiagonal form, using orthogonal similarity transformations.
        ! Then whenever possible, DSYEVR computes the eigenspectrum using Multiple Relatively Robust Representations (MR).
        !
        jobz = 'V'
        vrange(1) = -0.0_rk ; vrange(2) = (job%vibenermax(istate))*sc
        if (.not.job%zShiftPECsToZero) vrange(1) = -safe_max
        irange(1) = 1 ; irange(2) = min(job%vibmax(istate),Ndimen)
        nroots = Ndimen
        rng = 'A'
        !
        if (job%vibmax(istate)/=1e8) then
          rng = 'I'
        elseif (job%vibenermax(istate)<1e8) then
          rng = 'V'
        endif
        !
        call lapack_syevr(vibmat,vibener,rng=rng,jobz=jobz,iroots=nroots,vrange=real(vrange,kind=8),irange=irange)
        !
      endif
      !
      if (nroots<1) then
        nroots = 1
        vibener = 0
        vibmat = 0
        vibmat(1,1) = 1.0_rk
      endif
      !
      Nstates = Omega_grid(iomega)%Nstates
      vibstates(:,:)  = 0
      !
      iroot = 0 
      ! select lowest vmax states for each term 
      do i=1,nroots
        !
        imaxcontr = maxloc(vibmat(:,i)**2,dim=1,mask=vibmat(:,i)**2.ge.small_)
        !
        ilevel = ceiling(real(imaxcontr,rk)/real(ngrid,rk))
        !
        istate  = Omega_grid(iomega)%qn(ilevel)%istate
        !
        if ( vibstates(istate,iomega)<vibmax_omega(istate,iomega) ) then 
          !
          vibstates(istate,iomega) = vibstates(istate,iomega) + 1
          !
          iroot = iroot + 1 
          !
          ! write the pure vibrational energies and the corresponding eigenfunctions into global matrices
          contracted(iomega)%vector(:,iroot) = vibmat(:,i)
          contracted(iomega)%energy(iroot)   = vibener(i)
          contrenergy(totalroots+iroot) = vibener(i)
          !
        endif
        !
      enddo
      !
      nroots = iroot
      !
      ! assign the eigenstates with quanta
      do i=1,nroots
        !
        contracted(iomega)%ilevel(i) = totalroots+i
        !
        imaxcontr = maxloc(contracted(iomega)%vector(:,i)**2,dim=1,mask=contracted(iomega)%vector(:,i)**2.ge.small_)
        !
        ilevel = ceiling(real(imaxcontr,rk)/real(ngrid,rk))
        !
        icontrvib(totalroots + i)%ilevel =  ilevel
        icontrvib(totalroots + i)%omega  =  omega
        icontrvib(totalroots + i)%iomega =  iomega
        icontrvib(totalroots + i)%istate =  Omega_grid(iomega)%qn(ilevel)%istate
        icontrvib(totalroots + i)%ilambda=  Omega_grid(iomega)%qn(ilevel)%ilambda
        icontrvib(totalroots + i)%sigma  =  Omega_grid(iomega)%qn(ilevel)%sigma
        icontrvib(totalroots + i)%v = i-1
        icontrvib(totalroots + i)%ivib = i
        !
      enddo
      !
      ! increment the global counter of the vibrational states
      !
      totalroots = totalroots + nroots
      !
      ! dealocate some objects
      !
      deallocate(vibmat,vibener)
      call ArrayStop('vibmat')
      call ArrayStop('vibener')
      !
      !deallocate(vibmat_rk)
      !call ArrayStop('vibmat_rk')
      !
      !allocate(matelem_rk(totalroots,totalroots),stat=alloc)
      !call ArrayStart('matelem_rk',alloc,size(matelem_rk),kind(matelem_rk))
      !
      !deallocate(vec)
      !call ArrayStop('vec')
      !
    enddo
    !
    ! sorting basis states (energies, basis functions and quantum numbers) from different
    ! states all together according with their energies
    !
    do i = 1,totalroots
      !
      energy_ = contrenergy(i)
      !
      do j=i+1,totalroots
        !
        energy_j = contrenergy(j)
        !
        if ( energy_>energy_j ) then
          !
          ! energy
          !
          energy_=energy_j
          contrenergy(j) = contrenergy(i)
          contrenergy(i) = energy_
          !
          ! basis function
          !
          !vec(:) = contrfunc(:,j)
          !contrfunc(:,j) = contrfunc(:,i)
          !contrfunc(:,i) = vec(:)
          !
          ! qunatum numbers
          !
          icontrvib_ = icontrvib(j)
          icontrvib(j) = icontrvib(i)
          icontrvib(i) = icontrvib_
          !
        endif
        !
      enddo
      !
    enddo
    !
    ! print out the vibrational fields in the J=0 representaion
    if (iverbose>=4) then
      write(out,'(/"Vibrational (contracted) energies: ")')
      write(out,'("    i        Energy/cm    State v"/)')
      !
      ! reset the vibrational count to zero 
      do i = 1,totalroots
        icontrvib(i)%v = 0 
      enddo
      !
      ! assign v by a simply count of different states and omega 
      do i = 1,totalroots
        !
        loop_j_find_v_count : do j = i-1,1,-1
          !
          istate = icontrvib(j)%istate
          iomega = icontrvib(j)%iomega
          !
          if (istate==icontrvib(i)%istate.and.iomega==icontrvib(i)%iomega) then
            icontrvib(i)%v = icontrvib(j)%v+1
            exit loop_j_find_v_count
          endif
          !
        enddo loop_j_find_v_count
        !
        if (icontrvib(i)%omega<0) cycle
        ilevel = icontrvib(i)%ilevel
        write(out,'(i5,f18.6," [ ",2i4,f8.1," ] ",a)') i,( contrenergy(i)-contrenergy(1))/sc,ilevel,icontrvib(i)%v,&
          icontrvib(i)%omega,trim(poten(icontrvib(i)%istate)%name)
      enddo
    endif
    !
    if (job%print_vibrational_energies_to_file ) then
      !
      call IOstart("print vibrational energies to file",u1)
      !
      open(unit=u1, file='J0_vibrational_energies.dat',status='replace',action='write')
      write(u1,'(/"Vibrational (contracted) energies: ")')
      write(u1,'("    i        Energy/cm    State v"/)')
      do i = 1,totalroots
        ilevel = icontrvib(i)%istate
        write(u1,'(i5,f18.6," [ ",2i4,f8.1," ] ",a)') i,(contrenergy(i))/sc,ilevel,icontrvib(i)%v,&
          icontrvib(i)%omega,trim(poten(icontrvib(i)%istate)%name)
      enddo
      close(u1)
      call IOstop("print vibrational energies to file")
    endif
    !
    !
    ! check the orthogonality of the basis
    !
    if (iverbose>=3) then
      !
      if (iverbose>=6) write(out,'(/"Check the contracted basis for ortho-normality")')
      !
      if (action%intensity.and.intensity%overlap) then
        !
        write(out,'(/"Vibrational overlap integrals: ")')
        ! write(out,'("    State-i    <i|j>   State-j"/)')
        write(out,"(1x,a7,1x,a7,6x,a10)") 'State-i','State-j', '<i|j>'
        !
      endif
      !
      !omp parallel do private(ilevel,jlevel,psipsi_t) schedule(guided)
      do ilevel = 1,totalroots
        iomega = icontrvib(ilevel)%iomega
        i = icontrvib(ilevel)%v+1
        do jlevel = 1,ilevel

          jomega = icontrvib(jlevel)%iomega
          j = icontrvib(jlevel)%v+1
          !
          if (iomega/=jomega) cycle
          !
          psipsi_t  = sum(contracted(iomega)%vector(:,i)*contracted(jomega)%vector(:,j))
          !
          if (iverbose>=6) then
            if (icontrvib(ilevel)%ilevel/=icontrvib(jlevel)%ilevel&
                .and.ilevel/=jlevel.and.abs(psipsi_t)>sqrt(small_)) then
              write(out,"('orthogonality is brocken : <',i4,'|',i4,'> (',f16.6,')')") ilevel,jlevel,psipsi_t
              stop 'Brocken orthogonality'
            endif
            !
            if (ilevel==jlevel.and.abs(psipsi_t-1.0_rk)>sqrt(small_)) then
              write(out,"('normalization is brocken:  <',i4,'|',i4,'> (',f16.6,')')") ilevel,jlevel,psipsi_t
              stop 'Brocken normalization'
            endif
          endif
          !
          ! Reporting the quality of the matrix elemenst
          !
          if (action%intensity.and.intensity%overlap.and.&
              icontrvib(ilevel)%ilevel/=icontrvib(jlevel)%ilevel) then
            !
            write(out,'("<",i2,",",i4,"|",i2,",",i4,"> = ",es18.8)') icontrvib(ilevel)%ilevel,    &
              icontrvib(ilevel)%v,            &
              icontrvib(jlevel)%ilevel,       &
              icontrvib(jlevel)%v,            &
              psipsi_t
          endif
          !
          if (iverbose>=6) then
            if (ilevel/=jlevel) then
              write(out,"('<',i4,'|',i4,'> = ',e16.2,'<-',8x,'0.0')") ilevel,jlevel,psipsi_t
            else
              write(out,"('<',i4,'|',i4,'> = ',f16.2,'<-',8x,'1.0')") ilevel,jlevel,psipsi_t
            endif
          endif
          !
        enddo
      enddo
      !omp end parallel do
      !
    endif
    !
    deallocate(Kinmat)
    call ArrayStop('kinmat')
    deallocate(Kinmat1)
    call ArrayStop('kinmat1')
    !
    if (iverbose>=4) call TimerStop('Solve vibrational part')
    !
  end subroutine Solve_vibrational_problem_for_Omega_states


  subroutine Solve_vibrational_problem_for_Omega_states_independently(iverbose,ngrid,Nomega_states,sc,totalroots,&
                                                        icontrvib,contrenergy,Nlambdasigmas_max,contracted,LobWeights,LobDerivs)
    !
    use lapack
    !
    implicit none
    !
    integer(ik),intent(in) :: iverbose,Nomega_states,ngrid,Nlambdasigmas_max
    !type(Omega_gridT),intent(in) :: omega_grid(Nomegas)
    real(rk),intent(in)       :: sc
    integer(ik),intent(out)   :: totalroots
    type(contract_solT),intent(inout) :: contracted(Nomegas,Nlambdasigmas_max)
    type(quantaT),intent(out) :: icontrvib(ngrid*Nomega_states)
    real(rk),intent(out)      :: contrenergy(ngrid*Nomega_states)
    real(rk),intent(in),optional :: LobWeights(ngrid),LobDerivs(ngrid,ngrid) ! Lobatto weights and derivatives (LOBATTO)
    !
    integer(ik) :: alloc,iomega,jomega,ilevel,jlevel,Nlambdasigmas,igrid,Nroots,i,j,istate,u1
    integer(ik) :: Ndimen,imaxcontr,icount_state,ivibmax
    real(rk)    :: omega,b_rot,epot
    real(rk)    :: psipsi_t
    real(rk),allocatable    :: vibmat(:,:),vibener(:),Kinmat(:,:)
    character(len=1)        :: rng,jobz
    real(rk)                :: vrange(2)
    integer(ik)             :: irange(2),Nstates,iroot
    integer                 :: vibstates(Nestates,Nomegas),vibmax_omega(Nestates,Nomegas)
    !
    !
    ! map the vbax limits to omegas from states
    !
    vibmax_omega = maxval(job%vibmax(:))
    !
    b_rot = aston/amass
    !
    totalroots = 0
    !
    allocate(kinmat(Ngrid,Ngrid),stat=alloc)
    call ArrayStart('kinmat',alloc,size(kinmat),kind(kinmat))
    !
    ! vibrational kinetic energy (for the Lobatto DVR with the precomputed Lobatto weights and derivatives if provided)
    !
    if (present(LobWeights).and.present(LobDerivs)) then
      call kinetic_energy_grid_points(ngrid,kinmat,LobWeights=LobWeights,LobDerivs=LobDerivs)
    else
      call kinetic_energy_grid_points(ngrid,kinmat)
    endif
    !
    Ndimen = ngrid
    !
    allocate(vibmat(Ndimen,Ndimen),vibener(Ndimen),stat=alloc)
    call ArrayStart('vibmat',alloc,size(vibmat),kind(vibmat))
    call ArrayStart('vibener',alloc,size(vibener),kind(vibmat))
    !
    icount_state = 0 
    !
    do iomega=1,Nomegas
      !
      omega  = Omega_grid(iomega)%omega
      !
      if (omega<0) cycle
      !
      Nlambdasigmas = omega_grid(iomega)%Nstates
      !
      vibmat = 0
      !
      do ilevel = 1,Nlambdasigmas
        !
        if (iverbose>=4) call TimerStart('Build vibrational Hamiltonian')
        !
        if (iverbose>=6) write(out,'("ilevel = ",i0)') ilevel
        !
        icount_state = icount_state + 1
        !
        vibmat = kinmat
        !
        !omp parallel do private(igrid,epot,ielem) shared(vibmat) schedule(guided)
        do igrid =1, ngrid
          !
          if (iverbose>=6) write(out,'("igrid = ",i0)') igrid
          !
          ! the centrifugal factor will be needed for the L**2 term
          !
          !f_rot=b_rot/r(igrid)**2*sc
          !
          ! the diagonal term with the potential function
          !
          epot = omega_grid(iomega)%energy(ilevel,igrid)*sc
          !
          ! the diagonal matrix element will include PEC +L**2 as well as the vibrational kinetic contributions.
          vibmat(igrid,igrid) = vibmat(igrid,igrid) + epot
          !
        enddo
        !omp end parallel do
        !
        if (iverbose>=4) call TimerStop('Build vibrational Hamiltonian')
        !
        istate = Omega_grid(iomega)%basis(1)%istate
        !
        if (icount_state<=size(job%vibmax)) then
          ivibmax = job%vibmax(icount_state)
        endif
        !
        if (ivibmax>0) then !Ndimen/2  
          !
          call lapack_syev(vibmat,vibener)
          !
          Nroots = Ndimen
          !
          ! we need only these many roots
          Nroots = min(Ndimen,ivibmax)
          !
          ! or as many as below job%upper_ener if required by the input
          if ((job%vibenermax(istate))<safe_max) then
            nroots = maxloc(vibener(:)-vibener(1),dim=1,mask=vibener(:).le.job%vibenermax(istate)*sc)
          endif
          !
        else
          !
          ! some diagonalizers needs the following parameters to be defined
          !
          ! diagonalize the vibrational hamiltonian using the DSYEVR routine from LAPACK
          ! DSYEVR computes selected eigenvalues and, optionally, eigenvectors of a real n by n symmetric matrix A.
          ! The matrix is first reduced to tridiagonal form, using orthogonal similarity transformations.
          ! Then whenever possible, DSYEVR computes the eigenspectrum using Multiple Relatively Robust Representations (MR).
          !
          jobz = 'V'
          vrange(1) = -0.0_rk ; vrange(2) = (job%vibenermax(istate))*sc
          if (.not.job%zShiftPECsToZero) vrange(1) = -safe_max
          irange(1) = 1 ; irange(2) = min(ivibmax,Ndimen)
          nroots = Ndimen
          rng = 'A'
          !
          if (ivibmax/=1e8) then
            rng = 'I'
          elseif (job%vibenermax(istate)<1e8) then
            rng = 'V'
          endif
          !
          call lapack_syevr(vibmat,vibener,rng=rng,jobz=jobz,iroots=nroots,vrange=real(vrange,kind=8),irange=irange)
          !
        endif
        !
        if (nroots<1) then
          nroots = 1
          vibener = 0
          vibmat = 0
          vibmat(1,1) = 1.0_rk
        endif
        !
        Nstates = Omega_grid(iomega)%Nstates
        vibstates(:,:)  = 0
        !
        iroot = 0 
        ! select lowest vmax states for each term 
        do iroot=1,nroots
          !
          !imaxcontr = maxloc(vibmat(:,i)**2,dim=1,mask=vibmat(:,i)**2.ge.small_)
          !
          istate  = Omega_grid(iomega)%qn(ilevel)%istate
          !
          !if ( vibstates(istate,iomega)<vibmax_omega(istate,iomega) ) then 
            !
            vibstates(istate,iomega) = vibstates(istate,iomega) + 1
            !
            !iroot = iroot + 1 
            !
            ! write the pure vibrational energies and the corresponding eigenfunctions into global matrices
            contracted(iomega,ilevel)%vector(:,iroot) = vibmat(:,iroot)
            contracted(iomega,ilevel)%energy(iroot)   = vibener(iroot)
            contrenergy(totalroots+iroot) = vibener(iroot)
            !
          !endif
          !
        enddo
        !
        !nroots = iroot
        !
        contracted(iomega,ilevel)%Ndimen = nroots
        !
        ! assign the eigenstates with quanta
        do i=1,nroots
          !
          contracted(iomega,ilevel)%ilevel(i) = totalroots+i
          !
          imaxcontr = maxloc(contracted(iomega,ilevel)%vector(:,i)**2,dim=1, & 
                             mask=contracted(iomega,ilevel)%vector(:,i)**2.ge.small_)
          !
          icontrvib(totalroots + i)%ilevel =  ilevel
          icontrvib(totalroots + i)%omega  =  omega
          icontrvib(totalroots + i)%iomega =  iomega
          icontrvib(totalroots + i)%istate =  Omega_grid(iomega)%qn(ilevel)%istate
          icontrvib(totalroots + i)%ilambda=  Omega_grid(iomega)%qn(ilevel)%ilambda
          icontrvib(totalroots + i)%sigma  =  Omega_grid(iomega)%qn(ilevel)%sigma
          icontrvib(totalroots + i)%v = i-1
          icontrvib(totalroots + i)%ivib = i
          icontrvib(totalroots + i)%iroot = i
          !
        enddo
        !
        ! increment the global counter of the vibrational states
        !
        totalroots = totalroots + nroots
        !
      enddo
      !
    enddo
    !
    ! dealocate some objects
    !
    deallocate(vibmat,vibener)
    call ArrayStop('vibmat')
    call ArrayStop('vibener')
    !
    ! sorting basis states (energies, basis functions and quantum numbers) from different
    ! states all together according with their energies
    !
    !do i = 1,totalroots
    !  !
    !  energy_ = contrenergy(i)
    !  !
    !  do j=i+1,totalroots
    !    !
    !    energy_j = contrenergy(j)
    !    !
    !    if ( energy_>energy_j ) then
    !      !
    !      ! energy
    !      !
    !      energy_=energy_j
    !      contrenergy(j) = contrenergy(i)
    !      contrenergy(i) = energy_
    !      !
    !      ! basis function
    !      !
    !      !vec(:) = contrfunc(:,j)
    !      !contrfunc(:,j) = contrfunc(:,i)
    !      !contrfunc(:,i) = vec(:)
    !      !
    !      ! qunatum numbers
    !      !
    !      icontrvib_ = icontrvib(j)
    !      icontrvib(j) = icontrvib(i)
    !      icontrvib(i) = icontrvib_
    !      !
    !    endif
    !    !
    !  enddo
    !  !
    !enddo
    !
    ! print out the vibrational fields in the J=0 representaion
    if (iverbose>=4) then
      write(out,'(/"Vibrational (contracted) energies: ")')
      write(out,'("    i        Energy/cm    State v"/)')
      !
      ! reset the vibrational count to zero 
      do i = 1,totalroots
        icontrvib(i)%v = 0 
      enddo
      !
      ! assign v by simply counting different states and omega 
      do i = 1,totalroots
        !
        loop_j_find_v_count : do j = i-1,1,-1
          !
          istate = icontrvib(j)%istate
          iomega = icontrvib(j)%iomega
          !
          if (istate==icontrvib(i)%istate.and.iomega==icontrvib(i)%iomega) then
            icontrvib(i)%v = icontrvib(j)%v+1
            exit loop_j_find_v_count
          endif
          !
        enddo loop_j_find_v_count
        !
        if (icontrvib(i)%omega<0) cycle
        ilevel = icontrvib(i)%ilevel
        write(out,'(i5,f18.6," [ ",2i4,f8.1," ] ",a)') i,( contrenergy(i)-contrenergy(1))/sc,ilevel,icontrvib(i)%v,&
          icontrvib(i)%omega,trim(poten(icontrvib(i)%istate)%name)
      enddo
    endif
    !
    if (job%print_vibrational_energies_to_file ) then
      !
      call IOstart("print vibrational energies to file",u1)
      !
      open(unit=u1, file='J0_vibrational_energies.dat',status='replace',action='write')
      write(u1,'(/"Vibrational (contracted) energies: ")')
      write(u1,'("    i        Energy/cm    State v"/)')
      do i = 1,totalroots
        ilevel = icontrvib(i)%istate
        write(u1,'(i5,f18.6," [ ",2i4,f8.1," ] ",a)') i,(contrenergy(i))/sc,ilevel,icontrvib(i)%v,&
          icontrvib(i)%omega,trim(poten(icontrvib(i)%istate)%name)
      enddo
      close(u1)
      call IOstop("print vibrational energies to file")
    endif
    !
    !
    ! check the orthogonality of the basis
    !
    if (iverbose>=6.or.action%intensity.and.intensity%overlap) then
      !
      stop "overlap option is not working in omega"
      !
      if (iverbose>=6) write(out,'(/"Check the contracted basis for ortho-normality")')
      !
      if (action%intensity.and.intensity%overlap) then
        !
        write(out,'(/"Vibrational overlap integrals: ")')
        ! write(out,'("    State-i    <i|j>   State-j"/)')
        write(out,"(1x,a7,1x,a7,6x,a10)") 'State-i','State-j', '<i|j>'
        !
      endif
      !
      !omp parallel do private(ilevel,jlevel,psipsi_t) schedule(guided)
      do ilevel = 1,totalroots
        iomega = icontrvib(ilevel)%iomega
        i = icontrvib(ilevel)%v+1
        do jlevel = 1,ilevel

          jomega = icontrvib(jlevel)%iomega
          j = icontrvib(jlevel)%v+1
          !
          if (iomega/=jomega) cycle
          !
          psipsi_t  = sum(contracted(iomega,ilevel)%vector(:,i)*contracted(jomega,ilevel)%vector(:,j))
          !
          if (iverbose>=6) then
            if (icontrvib(ilevel)%ilevel/=icontrvib(jlevel)%ilevel&
                .and.ilevel/=jlevel.and.abs(psipsi_t)>sqrt(small_)) then
              write(out,"('orthogonality is brocken : <',i4,'|',i4,'> (',f16.6,')')") ilevel,jlevel,psipsi_t
              stop 'Brocken orthogonality'
            endif
            !
            if (ilevel==jlevel.and.abs(psipsi_t-1.0_rk)>sqrt(small_)) then
              write(out,"('normalization is brocken:  <',i4,'|',i4,'> (',f16.6,')')") ilevel,jlevel,psipsi_t
              stop 'Brocken normalization'
            endif
          endif
          !
          ! Reporting the quality of the matrix elemenst
          !
          if (action%intensity.and.intensity%overlap.and.&
              icontrvib(ilevel)%ilevel/=icontrvib(jlevel)%ilevel) then
            !
            write(out,'("<",i2,",",i4,"|",i2,",",i4,"> = ",es18.8)') icontrvib(ilevel)%ilevel,    &
              icontrvib(ilevel)%v,            &
              icontrvib(jlevel)%ilevel,       &
              icontrvib(jlevel)%v,            &
              psipsi_t
          endif
          !
          if (iverbose>=6) then
            if (ilevel/=jlevel) then
              write(out,"('<',i4,'|',i4,'> = ',e16.2,'<-',8x,'0.0')") ilevel,jlevel,psipsi_t
            else
              write(out,"('<',i4,'|',i4,'> = ',f16.2,'<-',8x,'1.0')") ilevel,jlevel,psipsi_t
            endif
          endif
          !
        enddo
      enddo
      !omp end parallel do
      !
    endif
    !
    deallocate(Kinmat)
    call ArrayStop('kinmat')
    !
    if (iverbose>=4) call TimerStop('Solve vibrational part')
    !
  end subroutine Solve_vibrational_problem_for_Omega_states_independently



  subroutine Solve_vibrational_problem_for_Omega_states_coupled(iverbose,ngrid,Nomega_states,sc,totalroots,&
                                                                icontrvib,contrenergy,Nlambdasigmas_max,contracted,&
                                                                ilabel,LobWeights,LobDerivs)
    !
    ! The J=0 vibrational basis set for the Omega representation from the coupled-channel problems
    ! (CONTRACTION OMEGA COUPLED).
    !
    ! For each Omega>=0 block the J-independent vibrational problem is solved on the grid for all channels
    ! (adiabatic Omega-states) of this Omega simultaneously:
    !
    !   H = T + V_Omega(r) - hbar^2/(2mu) (A d/dr + d/dr A) + hbar^2/(2mu) A A^T,  A = U^T dU/dr,
    !
    ! where V_Omega(r) are the adiabatic Omega-potentials. In the grid (DVR) representation the NAC matrix element
    ! between the channel i at r_g and the channel j at r_g' is K1(g,g') [A_ij(r_g)+A_ij(r_g')], where K1 = kinmat1
    ! is the antisymmetric first-derivative matrix (see kinetic_energy_grid_points), i.e. the same representation of
    ! the NACs as used in the rovibronic matrix for the uncoupled basis set.
    ! For the Omega=0 block with channels of both sigma_v parities the coupled problems are solved separately for each
    ! parity (the NACs between channels of different parities vanish), so that each contracted function has a well
    ! defined parity.
    ! The lowest eigenvectors are used as (multi-channel) contracted vibrational functions. Their number is the sum of
    ! vmax of the channels (the same as in the uncoupled case), optionally limited by enermax.
    ! They are stored in contracted(iomega,1), with the components of the channel ilevel in the elements
    ! (ilevel-1)*ngrid+1:ilevel*ngrid, sorted by energy and labelled by their dominant channel (ilabel).
    ! In the rovibronic basis set they are all assigned to the pseudo-channel ilevel = 1.
    !
    use lapack
    !
    implicit none
    !
    integer(ik),intent(in)    :: iverbose,Nomega_states,ngrid,Nlambdasigmas_max
    real(rk),intent(in)       :: sc
    integer(ik),intent(out)   :: totalroots
    type(contract_solT),intent(inout) :: contracted(Nomegas,Nlambdasigmas_max)
    type(quantaT),intent(out) :: icontrvib(ngrid*Nomega_states)
    real(rk),intent(out)      :: contrenergy(ngrid*Nomega_states)
    integer(ik),intent(out)   :: ilabel(ngrid*Nomega_states)
    real(rk),intent(in),optional :: LobWeights(ngrid),LobDerivs(ngrid,ngrid) ! Lobatto weights and derivatives (LOBATTO)
    !
    integer(ik) :: alloc,iomega,ilevel,jlevel,Nchannels,Ndimen,Ndimen_g,igrid,jgrid,iterm,i,j,k,nroots,nkeep
    integer(ik) :: nkeep_g,nroots_g,icount_state,ivibmax,istate,ioff,joff,u1,irange(2),ngroups,igroup,nch_g,ich,jch
    real(rk)    :: omega,f_nac,enermax_,energy_
    real(rk),allocatable    :: vibmat(:,:),vibener(:),kinmat(:,:),kinmat1(:,:),weights(:),weight_max(:)
    real(rk),allocatable    :: vec_block(:,:),ener_block(:)
    integer(ik),allocatable :: vcount(:),vmax_channel(:),chan(:),ichan_local(:),isort(:)
    type(fieldT),pointer    :: field
    character(len=1)        :: rng,jobz
    !
    if (iverbose>=6.or.action%intensity.and.intensity%overlap) then
      !
      stop "overlap option is not working in omega"
      !
    endif
    !
    allocate(kinmat(ngrid,ngrid),kinmat1(ngrid,ngrid),stat=alloc)
    call ArrayStart('kinmat',alloc,size(kinmat),kind(kinmat))
    call ArrayStart('kinmat1',alloc,size(kinmat1),kind(kinmat1))
    !
    ! vibrational kinetic energy and the antisymmetric first-derivative matrix (NACs)
    !
    if (present(LobWeights).and.present(LobDerivs)) then
      call kinetic_energy_grid_points(ngrid,kinmat,kinmat1,LobWeights=LobWeights,LobDerivs=LobDerivs)
    else
      call kinetic_energy_grid_points(ngrid,kinmat,kinmat1)
    endif
    !
    allocate(weight_max(ngrid*Nomega_states),stat=alloc)
    call ArrayStart('weight_max',alloc,size(weight_max),kind(weight_max))
    !
    totalroots = 0
    icount_state = 0
    ivibmax = ngrid
    !
    if (iverbose>=3) write(out,'(/"Coupled-channel J=0 vibrational problems for each Omega (CONTRACTION OMEGA COUPLED):")')
    !
    do iomega = 1,Nomegas
      !
      omega = Omega_grid(iomega)%omega
      !
      if (omega<0) cycle
      !
      Nchannels = Omega_grid(iomega)%Nstates
      !
      if (Nchannels==0) cycle
      !
      Ndimen = Nchannels*ngrid
      !
      allocate(vmax_channel(Nchannels),chan(Nchannels),ichan_local(Nchannels),weights(Nchannels),vcount(Nchannels),&
               stat=alloc)
      if (alloc/=0) stop 'Solve_vibrational_problem_for_Omega_states_coupled: cannot allocate vmax_channel'
      !
      ! vmax of each channel, mapped onto the channels in the same order as for the uncoupled basis set
      !
      do ilevel = 1,Nchannels
        icount_state = icount_state + 1
        if (icount_state<=size(job%vibmax)) ivibmax = job%vibmax(icount_state)
        vmax_channel(ilevel) = max(0,min(ivibmax,ngrid))
      enddo
      !
      ! channel groups: the Omega=0 channels of different sigma_v parities are treated separately
      !
      ngroups = 1
      !
      if (nint(2.0_rk*omega)==0) then
        if (any(Omega_grid(iomega)%qn(1:Nchannels)%iparity/=Omega_grid(iomega)%qn(1)%iparity)) ngroups = 2
      endif
      !
      ! the total number of roots to be kept for this Omega
      !
      nkeep = 0
      !
      do igroup = 1,ngroups
        nch_g = 0
        nkeep_g = 0
        do ilevel = 1,Nchannels
          if (ngroups==2.and.Omega_grid(iomega)%qn(ilevel)%iparity/=igroup-1) cycle
          nch_g = nch_g + 1
          nkeep_g = nkeep_g + vmax_channel(ilevel)
        enddo
        if (nch_g>0) nkeep = nkeep + max(1,min(nkeep_g,nch_g*ngrid))
      enddo
      !
      allocate(vec_block(Ndimen,nkeep),ener_block(nkeep),isort(nkeep),stat=alloc)
      call ArrayStart('vec_block',alloc,size(vec_block),kind(vec_block))
      !
      vec_block = 0
      nroots = 0
      !
      do igroup = 1,ngroups
        !
        ! the channels of this group
        !
        nch_g = 0
        ichan_local = 0
        !
        do ilevel = 1,Nchannels
          if (ngroups==2.and.Omega_grid(iomega)%qn(ilevel)%iparity/=igroup-1) cycle
          nch_g = nch_g + 1
          chan(nch_g) = ilevel
          ichan_local(ilevel) = nch_g
        enddo
        !
        if (nch_g==0) cycle
        !
        Ndimen_g = nch_g*ngrid
        !
        nkeep_g = 0
        do ich = 1,nch_g
          nkeep_g = nkeep_g + vmax_channel(chan(ich))
        enddo
        nkeep_g = max(1,min(nkeep_g,Ndimen_g))
        !
        allocate(vibmat(Ndimen_g,Ndimen_g),vibener(Ndimen_g),stat=alloc)
        call ArrayStart('vibmat',alloc,size(vibmat),kind(vibmat))
        call ArrayStart('vibener',alloc,size(vibener),kind(vibener))
        !
        if (iverbose>=4) call TimerStart('Build vibrational Hamiltonian')
        !
        vibmat = 0
        !
        ! kinetic energy and the adiabatic Omega-potentials (diagonal in the channels)
        !
        do ich = 1,nch_g
          !
          ioff = (ich-1)*ngrid
          !
          vibmat(ioff+1:ioff+ngrid,ioff+1:ioff+ngrid) = kinmat(1:ngrid,1:ngrid)
          !
          do igrid = 1,ngrid
            vibmat(ioff+igrid,ioff+igrid) = vibmat(ioff+igrid,ioff+igrid) + Omega_grid(iomega)%energy(chan(ich),igrid)*sc
          enddo
          !
        enddo
        !
        ! NACs, -hbar^2/(2mu) (A d/dr + d/dr A): <i,g|..|j,g'> = K1(g,g') [A_ij(r_g)+A_ij(r_g')], with A_ji = -A_ij
        !
        do iterm = 1,NNAC_omega
          !
          field => NAC_omega_obj(iterm)
          !
          if (field%iomega/=iomega) cycle
          !
          ilevel = field%ilevel
          jlevel = field%jlevel
          !
          if (ilevel>=jlevel) cycle
          !
          ich = ichan_local(ilevel)
          jch = ichan_local(jlevel)
          !
          ! channels of different parities (vanishing NACs)
          if (ich==0.or.jch==0) cycle
          !
          ioff = (ich-1)*ngrid
          joff = (jch-1)*ngrid
          !
          !$omp parallel do private(jgrid,igrid,f_nac) shared(vibmat) schedule(static)
          do jgrid = 1,ngrid
            do igrid = 1,ngrid
              !
              f_nac = kinmat1(igrid,jgrid)*(field%gridvalue(igrid)+field%gridvalue(jgrid))
              !
              vibmat(ioff+igrid,joff+jgrid) = vibmat(ioff+igrid,joff+jgrid) + f_nac
              vibmat(joff+jgrid,ioff+igrid) = vibmat(joff+jgrid,ioff+igrid) + f_nac
              !
            enddo
          enddo
          !$omp end parallel do
          !
        enddo
        !
        ! DBOC-like term hbar^2/(2mu) (A A^T)_ij (the objects are defined for all pairs i,j)
        !
        do iterm = 1,NDiab_omega
          !
          field => Diab_omega_obj(iterm)
          !
          if (field%iomega/=iomega) cycle
          !
          ich = ichan_local(field%ilevel)
          jch = ichan_local(field%jlevel)
          !
          if (ich==0.or.jch==0) cycle
          !
          ioff = (ich-1)*ngrid
          joff = (jch-1)*ngrid
          !
          do igrid = 1,ngrid
            vibmat(ioff+igrid,joff+igrid) = vibmat(ioff+igrid,joff+igrid) + field%gridvalue(igrid)*sc
          enddo
          !
        enddo
        !
        if (iverbose>=4) call TimerStop('Build vibrational Hamiltonian')
        !
        ! the lowest nkeep_g eigenvalues and eigenvectors
        !
        if (nkeep_g<Ndimen_g) then
          !
          jobz = 'V'
          rng = 'I'
          irange(1) = 1 ; irange(2) = nkeep_g
          !
          call lapack_syevr(vibmat,vibener,rng=rng,jobz=jobz,iroots=nroots_g,irange=irange)
          !
        else
          !
          call lapack_syev(vibmat,vibener)
          nroots_g = Ndimen_g
          !
        endif
        !
        nroots_g = max(1,min(nroots_g,nkeep_g))
        !
        if (iverbose>=3) then
          if (ngroups==2) then
            write(out,'("  Omega = ",f6.1,": ",i3," channels (sigma_v parity ",a1,"), coupled problem of size ",i8)') &
                  omega,nch_g,merge('-','+',igroup==2),Ndimen_g
          else
            write(out,'("  Omega = ",f6.1,": ",i3," channels, coupled problem of size ",i8)') omega,nch_g,Ndimen_g
          endif
        endif
        !
        ! store the eigenvectors in the full (all channels) layout
        !
        do i = 1,nroots_g
          !
          nroots = nroots + 1
          ener_block(nroots) = vibener(i)
          !
          do ich = 1,nch_g
            ioff = (chan(ich)-1)*ngrid
            joff = (ich-1)*ngrid
            vec_block(ioff+1:ioff+ngrid,nroots) = vibmat(joff+1:joff+ngrid,i)
          enddo
          !
        enddo
        !
        deallocate(vibmat,vibener)
        call ArrayStop('vibmat')
        call ArrayStop('vibener')
        !
      enddo
      !
      ! sort the roots of this Omega by energy
      !
      do i = 1,nroots
        isort(i) = i
      enddo
      !
      do i = 2,nroots
        k = isort(i)
        energy_ = ener_block(k)
        j = i-1
        do while (j>=1)
          if (ener_block(isort(j))<=energy_) exit
          isort(j+1) = isort(j)
          j = j-1
        enddo
        isort(j+1) = k
      enddo
      !
      ! or only those below enermax if required by the input
      !
      istate = Omega_grid(iomega)%basis(1)%istate
      !
      if (job%vibenermax(istate)<safe_max) then
        enermax_ = job%vibenermax(istate)*sc
        nroots = max(1,count(ener_block(1:nroots)<=enermax_))
      endif
      !
      ! keep the multi-channel contracted functions in the channel slot 1
      !
      contracted(iomega,1)%Ndimen = nroots
      !
      allocate(contracted(iomega,1)%vector(Ndimen,nroots),contracted(iomega,1)%energy(nroots),&
               contracted(iomega,1)%ilevel(nroots),stat=alloc)
      call ArrayStart('contracted%vector',alloc,size(contracted(iomega,1)%vector),kind(contracted(iomega,1)%vector))
      call ArrayStart('contracted%energy',alloc,size(contracted(iomega,1)%energy),kind(contracted(iomega,1)%energy))
      call ArrayStart('contracted%ilevel',alloc,size(contracted(iomega,1)%ilevel),kind(contracted(iomega,1)%ilevel))
      !
      do i = 1,nroots
        contracted(iomega,1)%vector(1:Ndimen,i) = vec_block(1:Ndimen,isort(i))
        contracted(iomega,1)%energy(i) = ener_block(isort(i))
      enddo
      !
      do ilevel = 2,Nchannels
        contracted(iomega,ilevel)%Ndimen = 0
      enddo
      !
      ! labels: the dominant channel and the vibrational quantum number counted within this channel
      !
      vcount = 0
      !
      do i = 1,nroots
        !
        do ilevel = 1,Nchannels
          ioff = (ilevel-1)*ngrid
          weights(ilevel) = sum(contracted(iomega,1)%vector(ioff+1:ioff+ngrid,i)**2)
        enddo
        !
        ilevel = maxloc(weights,dim=1)
        vcount(ilevel) = vcount(ilevel) + 1
        !
        k = totalroots + i
        !
        contracted(iomega,1)%ilevel(i) = k
        contrenergy(k) = contracted(iomega,1)%energy(i)
        ilabel(k) = ilevel
        weight_max(k) = weights(ilevel)
        !
        icontrvib(k)%ilevel  = 1
        icontrvib(k)%omega   = omega
        icontrvib(k)%iomega  = iomega
        icontrvib(k)%istate  = Omega_grid(iomega)%qn(ilevel)%istate
        icontrvib(k)%ilambda = Omega_grid(iomega)%qn(ilevel)%ilambda
        icontrvib(k)%sigma   = Omega_grid(iomega)%qn(ilevel)%sigma
        icontrvib(k)%spin    = Omega_grid(iomega)%qn(ilevel)%spin
        icontrvib(k)%v       = vcount(ilevel)-1
        icontrvib(k)%ivib    = i
        icontrvib(k)%iroot   = i
        !
      enddo
      !
      if (iverbose>=3) write(out,'("  Omega = ",f6.1,": ",i6," roots kept")') omega,nroots
      !
      totalroots = totalroots + nroots
      !
      deallocate(vec_block,ener_block,isort)
      call ArrayStop('vec_block')
      deallocate(vmax_channel,chan,ichan_local,weights,vcount)
      !
    enddo
    !
    deallocate(kinmat,kinmat1)
    call ArrayStop('kinmat')
    call ArrayStop('kinmat1')
    !
    ! print out the contracted energies
    !
    if (iverbose>=4) then
      !
      write(out,'(/"Vibrational (contracted) energies, coupled Omega basis set: ")')
      write(out,'("    i        Energy/cm    Channel  v  Omega   Weight  State"/)')
      !
      do i = 1,totalroots
        write(out,'(i5,f18.6," [ ",2i4,f8.1," ] ",f8.4,2x,a)') i,(contrenergy(i)-contrenergy(1))/sc,ilabel(i),&
          icontrvib(i)%v,icontrvib(i)%omega,weight_max(i),trim(poten(icontrvib(i)%istate)%name)
      enddo
      !
    endif
    !
    if (job%print_vibrational_energies_to_file ) then
      !
      call IOstart("print vibrational energies to file",u1)
      !
      open(unit=u1, file='J0_vibrational_energies.dat',status='replace',action='write')
      write(u1,'(/"Vibrational (contracted) energies, coupled Omega basis set: ")')
      write(u1,'("    i        Energy/cm    Channel  v  Omega   Weight  State"/)')
      do i = 1,totalroots
        write(u1,'(i5,f18.6," [ ",2i4,f8.1," ] ",f8.4,2x,a)') i,contrenergy(i)/sc,ilabel(i),icontrvib(i)%v,&
          icontrvib(i)%omega,weight_max(i),trim(poten(icontrvib(i)%istate)%name)
      enddo
      close(u1)
      !
      call IOstop("print vibrational energies to file")
      !
    endif
    !
    deallocate(weight_max)
    call ArrayStop('weight_max')
    !
    if (iverbose>=4) call TimerStop('Solve vibrational part')
    !
  end subroutine Solve_vibrational_problem_for_Omega_states_coupled


  subroutine L_omega_create(NLplus_omega,onlycount)
    !
    implicit none
    !
    logical,intent(in) :: onlycount
    integer(ik),intent(inout) :: NLplus_omega
    !
    integer(ik)  :: ipermute,ilxly
    integer(ik)  :: i,j,istate_,jstate_,iLxy,imulti,jmulti,multi,multj
    real(rk)     :: spini_,spinj_,omegai,omegaj,omegai_,omegaj_
    real(rk)     :: sigmai,sigmaj
    integer(ik)  :: ilambda_,jlambda_,iomega,jomega,N_i,N_j,isigmav,ilambda_s,jlambda_s
    type(fieldT),pointer       :: field
    !
    NLplus_omega = 0
    !
    if (Nlxly==0) return
    !
    do iomega=1,Nomegas
      !
      omegai = Omega_grid(iomega)%omega
      !
      N_i = Omega_grid(iomega)%Nstates
      !
      do i = 1,N_i
        !
        do jomega=1,Nomegas
          !
          omegaj = Omega_grid(jomega)%omega
          !
          N_j = Omega_grid(jomega)%Nstates
          !
          do j = 1,N_j
            !
            ! assuming we will need L+ only
            !
            if (nint(omegai-omegaj)/=1) cycle
            !
            ! check if any Lxy objects satisfy this criteria
            !
            iLxy = 0
            !
            loop_Lxy : do ilxly =1,Nlxly
              !
              field => lxly(ilxly)
              !
              ! Also check that L+ is consistent with the selection rules
              !
              if ( field%istate==field%jstate .or.abs(field%lambda-field%lambdaj)/=1 ) then
                !
                write(out,"('The quantum numbers of the L+/Lx field ',2i3,' are inconsistent" // &
                      " with L+selection rules: ')") field%istate,field%jstate
                write(out,"('Delta Lamda = +/-1')")
                stop "Lx/L+ input is inconsistent with selection rules"
                !
              endif
              !
              !
              do ipermute  = 0,1
                !
                if (ipermute==0) then
                  !
                  istate_ = field%istate ; ilambda_ = field%lambda  ; spini_ = field%spini
                  jstate_ = field%jstate ; jlambda_ = field%lambdaj ; spinj_ = field%spinj
                  !
                else  ! permute
                  !
                  jstate_ = field%istate ; jlambda_ = field%lambda  ; spinj_ = field%spini
                  istate_ = field%jstate ; ilambda_ = field%lambdaj ; spini_ = field%spinj
                  !
                endif
                !
                ! ipermute only makes sense for different states
                !
                if (ipermute==1.and.istate_==jstate_.and.ilambda_==jlambda_) cycle
                !
                ! The sigma_v-images (-Lambda,-Sigma) of the input matrix element <Lambda|L+|Lambda'> must be included 
                ! as well (as in Transform_Sigma_Lambda_to_Omega_representation), 
                ! otherwise the L+ couplings between the negative-Omega blocks are missing
                !
                do isigmav = 0,1
                  !
                  if( isigmav==1.and. abs( field%lambda ) + abs( field%lambdaj )==0 ) cycle
                  !
                  ilambda_s = ilambda_*(-1)**isigmav
                  jlambda_s = jlambda_*(-1)**isigmav
                  !
                  multi = nint(2.0_rk*spini_+1.0_rk)
                  !
                  sigmai = -spini_-1.0_rk
                  do imulti = 1,multi
                    !
                    sigmai = sigmai + 1.0_rk
                    omegai_ = real(ilambda_s,rk)+sigmai
                    !
                    multj = nint(2.0_rk*spinj_+1.0_rk)
                    sigmaj = -spinj_-1.0_rk
                    do jmulti = 1,multj
                      !
                      sigmaj = sigmaj + 1.0_rk
                      omegaj_ = real(jlambda_s,rk)+sigmaj
                      !
                      if (nint(omegai_-omegai)==0.and.nint(omegaj_-omegaj)==0) then
                        iLxy = iLxy + 1
                        exit loop_Lxy
                      endif
                      !
                    enddo
                    !
                  enddo
                  !
                enddo
                !
              enddo
              !
            enddo  loop_Lxy
            !
            if (iLxy==0) cycle
            !
            NLplus_omega = NLplus_omega + 1
            !
            iLplus_omega(iomega,jomega,i,j) = NLplus_omega
            !
            if (.not.onlycount) then
              !
              L_omega_obj(NLplus_omega)%ilevel = i
              L_omega_obj(NLplus_omega)%omegai  = omegai
              L_omega_obj(NLplus_omega)%iomega  = iomega
              !
              L_omega_obj(NLplus_omega)%jlevel = j
              L_omega_obj(NLplus_omega)%omegaj  = omegaj
              L_omega_obj(NLplus_omega)%jomega  = jomega
              !
            endif
            !
          enddo
          !
        enddo
        !
      enddo
      !
    enddo
    !
  end subroutine L_omega_create
  !
  !
  subroutine S_omega_create(NSplus_omega,onlycount)
    !
    implicit none
    !
    integer(ik),intent(inout) :: NSplus_omega
    !
    logical,intent(in) :: onlycount
    real(rk)     :: sigmai,sigmaj,spini
    real(rk)     :: omegai,omegaj,spinj
    integer(ik)  :: iomega,jomega,N_i,N_j,i,j
    integer(ik)  :: istate,jstate
    integer(ik)  :: ilambda,jlambda
    !
    NSplus_omega = 0
    !
    if (onlycount) then 
       !
       do iomega=1,Nomegas
         !
         omegai = Omega_grid(iomega)%omega
         !
         N_i = Omega_grid(iomega)%Nstates
         !
         loop_j : do jomega=1,Nomegas
           !
           omegaj = Omega_grid(jomega)%omega
           !
           N_j = Omega_grid(jomega)%Nstates
           !
           do i = 1,N_i
             !
             istate  = Omega_grid(iomega)%basis(i)%istate
             ilambda = Omega_grid(iomega)%basis(i)%ilambda
             sigmai  =  Omega_grid(iomega)%basis(i)%sigma
             spini   = Omega_grid(iomega)%basis(i)%spin
             !
             do j = 1,N_j
               !
               jstate  = Omega_grid(jomega)%basis(j)%istate
               jlambda = Omega_grid(jomega)%basis(j)%ilambda
               sigmaj  = Omega_grid(jomega)%basis(j)%sigma
               spinj   = Omega_grid(jomega)%basis(j)%spin
               !
               ! apply selection rules for S+
               !
               if (nint(spini-spinj)/=0) cycle
               !
               if (nint(abs(sigmai-sigmaj))/=1.or.(ilambda/=jlambda)) cycle
               !
               NSplus_omega = NSplus_omega + N_i*N_j
               !
               NSplus_omega_each(iomega,jomega) = N_i*N_j
               !
               cycle loop_j 
               !
             enddo
             !
           enddo
           !
         enddo loop_j
         !
       enddo
       !
    else
       !
       do iomega=1,Nomegas
         !
         omegai = Omega_grid(iomega)%omega
         !
         N_i = Omega_grid(iomega)%Nstates
         !
         do jomega=1,Nomegas
            !
            N_j = Omega_grid(jomega)%Nstates
            !
            omegaj = Omega_grid(jomega)%omega
            !
            if (NSplus_omega_each(iomega,jomega)==0) cycle
            !
            do i = 1,N_i
              !
              do j = 1,N_j
                !
                NSplus_omega = NSplus_omega + 1
                !
                iSplus_omega(iomega,jomega,i,j) = NSplus_omega
                !
                S_omega_obj(NSplus_omega)%ilevel = i
                S_omega_obj(NSplus_omega)%omegai  = omegai
                S_omega_obj(NSplus_omega)%iomega  = iomega
                !
                S_omega_obj(NSplus_omega)%jlevel = j
                S_omega_obj(NSplus_omega)%omegaj  = omegaj
                S_omega_obj(NSplus_omega)%jomega  = jomega
                !
              enddo
              !
            enddo
            !
         enddo
         !
       enddo 
       !
    endif
    !
  end subroutine S_omega_create
  !
  !
  subroutine SR_omega_create(NSR_omega,onlycount)
    !
    implicit none
    !
    integer(ik),intent(inout) :: NSR_omega
    !
    logical,intent(in) :: onlycount
    integer(ik)  :: ipermute,iSR
    integer(ik)  :: i,j,istate_,jstate_,iSR_
    real(rk)     :: spini_,spinj_,omegai,omegaj
    real(rk)     :: sigmai,sigmaj
    integer(ik)  :: ilambda_,jlambda_,iomega,jomega,N_i,N_j,isigmav
    type(fieldT),pointer       :: field
    !
    NSR_omega = 0
    !
    if (Nsr==0) return
    !
    do iomega=1,Nomegas
      !
      omegai = Omega_grid(iomega)%omega
      !
      N_i = Omega_grid(iomega)%Nstates
      !
      do i = 1,N_i
        !
        do jomega=1,Nomegas
          !
          omegaj = Omega_grid(jomega)%omega
          !
          N_j = Omega_grid(jomega)%Nstates
          !
          do j = 1,N_j
            !
            if (abs(nint(omegai-omegaj))/=1) cycle
            !
            iSR_ = 0
            !
            loop_SR : do isr = 1,Nsr
              !
              field => spinrot(isr)
              !
              ! Using the J-free part of the J*S term
              ! 1. <Sigma,Omega,Lambda|HSR|Sigma+/-1,Omega+/-1,Lambda>
              ! For this term Lambda does not change
              !
              do ipermute  = 0,1
                !
                if (ipermute==0) then
                  !
                  istate_ = field%istate ; ilambda_ = field%lambda  ; spini_ = field%spini
                  jstate_ = field%jstate ; jlambda_ = field%lambdaj ; spinj_ = field%spinj
                  !
                else  ! permute
                  !
                  jstate_ = field%istate ; jlambda_ = field%lambda  ; spinj_ = field%spini
                  istate_ = field%jstate ; ilambda_ = field%lambdaj ; spini_ = field%spini
                  !
                endif
                !
                if (ilambda_/=jlambda_) cycle
                !
                ! however the permutation makes sense only when for non diagonal <State,Lambda,Spin|F|State',Lambda',Spin'>
                ! otherwise it will cause a double counting:
                !
                if (ipermute==1.and.istate_==jstate_.and.ilambda_==jlambda_) cycle
                !
                do isigmav = 0,1
                  !
                  ! the permutation is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
                  ! avoid the double counting.
                  if( isigmav==1.and. abs( field%lambda ) + abs( field%lambdaj )==0 ) cycle
                  !
                  ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
                  ilambda_ = ilambda_*(-1)**isigmav
                  jlambda_ = jlambda_*(-1)**isigmav
                  !
                  sigmai = omegai - real(ilambda_,rk)
                  sigmaj = omegaj - real(jlambda_,rk)
                  !
                  if (abs(sigmai)>spini_.or.abs(sigmaj)>spinj_) cycle
                  !
                  NSR_omega = NSR_omega + 1
                  !
                  iSR_omega(iomega,jomega,i,j) = NSR_omega
                  !
                  if (.not.onlycount) then
                    !
                    SR_omega_obj(NSR_omega)%ilevel = i
                    SR_omega_obj(NSR_omega)%omegai  = omegai
                    SR_omega_obj(NSR_omega)%iomega  = iomega
                    !
                    SR_omega_obj(NSR_omega)%jlevel = j
                    SR_omega_obj(NSR_omega)%omegaj  = omegaj
                    SR_omega_obj(NSR_omega)%jomega  = jomega
                    !
                  endif
                  !
                enddo
              enddo
              !
            enddo loop_SR
            !
          enddo
          !
        enddo
        !
      enddo
      !
    enddo
    !
  end subroutine SR_omega_create

  !
  subroutine Bob_omega_create(NBob_omega,onlycount)
    !
    implicit none
    !
    integer(ik),intent(inout) :: NBob_omega
    !
    logical,intent(in) :: onlycount
    integer(ik)  :: iBob
    integer(ik)  :: i,j,istate_,jstate_,iBob_
    real(rk)     :: spini_,spinj_,omegai,sigmaj
    real(rk)     :: sigmai
    integer(ik)  :: ilambda_,jlambda_,iomega,N_i,isigmav
    type(fieldT),pointer       :: field
    !
    NBob_omega = 0
    !
    if (Nbobrot==0) return
    !
    do iomega=1,Nomegas
      !
      omegai = Omega_grid(iomega)%omega
      !
      N_i = Omega_grid(iomega)%Nstates
      !
      do i = 1,N_i
        !
        do j = 1,N_i
          !
          iBob_ = 0
          !
          loop_Bob : do iBob = 1,Nbobrot
            !
            field => bobrot(iBob)
            !
            ! Bob is diagonal in everything
            !
            istate_ = field%istate ; ilambda_ = field%lambda  ; spini_ = field%spini
            jstate_ = field%jstate ; jlambda_ = field%lambdaj ; spinj_ = field%spinj
            !
            do isigmav = 0,1
              !
              ! the permutation is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
              ! avoid the double counting.
              if( isigmav==1.and.field%lambda==0 ) cycle
              !
              ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously);
              ! both lambdas must change sign, otherwise no objects are created for the -Omega blocks of Lambda>0 states
              ! (the J-dependent BOB-rot term was missing there)
              ilambda_ = field%lambda*(-1)**isigmav
              jlambda_ = field%lambdaj*(-1)**isigmav
              !
              sigmai = omegai - real(ilambda_,rk)
              sigmaj = omegai - real(jlambda_,rk)
              !
              if (abs(sigmai)>spini_) cycle
              if (abs(sigmaj)>spinj_) cycle
              !
              if (abs(nint(sigmaj-sigmai))/=0) cycle
              !
              NBob_omega = NBob_omega + 1
              !
              iBob_omega(iomega,i,j) = NBob_omega
              !
              if (.not.onlycount) then
                !
                Bob_omega_obj(NBob_omega)%ilevel = i
                Bob_omega_obj(NBob_omega)%omegai  = omegai
                Bob_omega_obj(NBob_omega)%iomega  = iomega
                !
                Bob_omega_obj(NBob_omega)%jlevel = j
                Bob_omega_obj(NBob_omega)%omegaj  = omegai
                Bob_omega_obj(NBob_omega)%jomega  = iomega
                !
              endif
              !
            enddo
            !
          enddo loop_Bob
          !
        enddo
        !
      enddo
      !
    enddo
    !
  end subroutine Bob_omega_create
  !
  !
  subroutine P2Q_omega_create(NP2Q_omega,onlycount)
    !
    implicit none
    !
    integer(ik),intent(inout) :: NP2Q_omega
    !
    logical,intent(in) :: onlycount
    integer(ik)  :: iP2Q
    integer(ik)  :: i,j,istate_,jstate_,iP2Q_
    real(rk)     :: spini_,spinj_,omegai,omegaj
    real(rk)     :: sigmai,sigmaj
    integer(ik)  :: ilambda_,jlambda_,iomega,jomega,N_i,N_j,isigmav
    type(fieldT),pointer       :: field
    !
    NP2Q_omega = 0
    !
    if (Nlambdap2q==0) return
    !
    do iomega=1,Nomegas
      !
      omegai = Omega_grid(iomega)%omega
      !
      N_i = Omega_grid(iomega)%Nstates
      !
      do i = 1,N_i
        !
        do jomega=1,Nomegas
          !
          omegaj = Omega_grid(jomega)%omega
          !
          N_j = Omega_grid(jomega)%Nstates
          !
          if ( abs(nint(omegai-omegaj))/=1 ) cycle
          !
          do j = 1,N_j
            !
            iP2Q_ = 0
            !
            loop_P2Q : do ip2q = 1,Nlambdap2q
              !
              field => lambdap2q(ip2q)
              !
              ! Using the J-free part of the J*S term of p2q
              ! <Sigma+/-1,Omega-/+1,Lambda=-/+1|HP2Q|SigmaOmega,Lambda=+/-1>
              !
              ! p2q is only for Lambda=+/-1 and only for the same electronic state
              !
              istate_ = field%istate ; ilambda_ = field%lambda  ; spini_ = field%spini
              jstate_ = field%jstate ; jlambda_ = field%lambdaj ; spinj_ = field%spinj
              !
              do isigmav = 0,1
                !
                ! the permutation is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
                ! avoid the double counting. Although this should not happen for opq
                if( isigmav==1.and.field%lambda==0 ) cycle
                !
                ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
                ilambda_ = ilambda_*(-1)**isigmav
                !
                ! lambda should change sign in p2q
                jlambda_ = -ilambda_
                !
                sigmai = omegai - real(ilambda_,rk)
                sigmaj = omegaj - real(jlambda_,rk)
                !
                if (abs(sigmai)>spini_.or.abs(sigmaj)>spini_.or.abs(nint(sigmaj-sigmai))/=1) cycle
                if (nint(sigmaj-sigmai)/=nint(omegai-omegaj)) cycle
                !
                NP2Q_omega = NP2Q_omega + 1
                !
                iP2Q_omega(iomega,jomega,i,j) = NP2Q_omega
                !
                if (.not.onlycount) then
                  !
                  P2Q_omega_obj(NP2Q_omega)%ilevel  = i
                  P2Q_omega_obj(NP2Q_omega)%omegai  = omegai
                  P2Q_omega_obj(NP2Q_omega)%iomega  = iomega
                  !
                  P2Q_omega_obj(NP2Q_omega)%jlevel  = j
                  P2Q_omega_obj(NP2Q_omega)%omegaj  = omegaj
                  P2Q_omega_obj(NP2Q_omega)%jomega  = jomega
                  !
                endif
              enddo
              !
            enddo loop_P2Q
            !
          enddo
          !
        enddo
        !
      enddo
      !
    enddo
    !
  end subroutine P2Q_omega_create
  !
  !
  subroutine Q_omega_create(NQ_omega,onlycount)
    !
    implicit none
    !
    integer(ik),intent(inout) :: NQ_omega
    !
    logical,intent(in) :: onlycount
    integer(ik)  :: iQ
    integer(ik)  :: i,j,istate_,jstate_,iQ_
    real(rk)     :: spini_,spinj_,omegai,omegaj
    real(rk)     :: sigmai,sigmaj
    integer(ik)  :: ilambda_,jlambda_,iomega,jomega,N_i,N_j,isigmav
    type(fieldT),pointer       :: field
    !
    NQ_omega = 0
    !
    if (Nlambdaq==0) return
    !
    do iomega=1,Nomegas
      !
      omegai = Omega_grid(iomega)%omega
      !
      N_i = Omega_grid(iomega)%Nstates
      !
      do i = 1,N_i
        !
        do jomega=1,Nomegas
          !
          omegaj = Omega_grid(jomega)%omega
          !
          N_j = Omega_grid(jomega)%Nstates
          !
          if ( abs(nint(omegai-omegaj))/=2 ) cycle
          !
          do j = 1,N_j
            !
            iQ_ = 0
            !
            loop_Q : do iq = 1,Nlambdaq
              !
              field => lambdaq(iq)
              ! Q-lambd-doubling
              ! <Sigma,Omega-/+2,Lambda=-/+1|Lambda-O|Sigma,Omega,-Lambda>
              !
              ! q is only for Lambda=+/-1 and only for the same electronic state
              !
              istate_ = field%istate ; ilambda_ = field%lambda  ; spini_ = field%spini
              jstate_ = field%jstate ; jlambda_ = field%lambdaj ; spinj_ = field%spinj
              !
              do isigmav = 0,1
                !
                ! the permutation is only needed if at least some of the quanta is not zero. otherwise it should be skipped to
                ! avoid the double counting. Although this should not happen for opq
                if( isigmav==1.and.field%lambda==0 ) cycle
                !
                ! do the sigmav transformations (it simply changes the sign of lambda and sigma simultaneously)
                ilambda_ = ilambda_*(-1)**isigmav
                !
                ! lambda should change sign in q
                jlambda_ = -ilambda_
                !
                sigmai = omegai - real(ilambda_,rk)
                sigmaj = omegaj - real(jlambda_,rk)
                !
                if (abs(sigmai)>spini_.or.abs(sigmaj)>spini_.or.abs(nint(sigmaj-sigmai))/=0) cycle
                if ((ilambda_-jlambda_)/=nint(omegai-omegaj)) cycle
                !
                NQ_omega = NQ_omega + 1
                !
                iQ_omega(iomega,jomega,i,j) = NQ_omega
                !
                if (.not.onlycount) then
                  !
                  Q_omega_obj(NQ_omega)%ilevel  = i
                  Q_omega_obj(NQ_omega)%omegai  = omegai
                  Q_omega_obj(NQ_omega)%iomega  = iomega
                  !
                  Q_omega_obj(NQ_omega)%jlevel  = j
                  Q_omega_obj(NQ_omega)%omegaj  = omegaj
                  Q_omega_obj(NQ_omega)%jomega  = jomega
                  !
                endif
              enddo
              !
            enddo loop_Q
            !
          enddo
          !
        enddo
        !
      enddo
      !
    enddo
    !
  end subroutine Q_omega_create
  !
  subroutine NAC_omega_create(NNAC_omega,onlycount)
    !
    implicit none
    !
    integer(ik),intent(inout) :: NNAC_omega
    !
    logical,intent(in) :: onlycount
    integer(ik)  :: i,j
    real(rk)     :: omegai
    integer(ik)  :: iomega,N_i
    !
    NNAC_omega = 0
    !
    if (nestates==0) return
    !
    if (onlycount) then
       !
       do iomega=1,Nomegas
         !
         omegai = Omega_grid(iomega)%omega
         !
         N_i = Omega_grid(iomega)%Nstates
         !
         do i = 1,N_i
           do j = 1,N_i
             if (i==j) cycle 
             !do iKin = 1,nestates
             NNAC_omega = NNAC_omega + 1
             !enddo
           enddo
         enddo
       enddo
       !
       return
       !
    endif    
    !
    do iomega=1,Nomegas
      !
      omegai = Omega_grid(iomega)%omega
      !
      N_i = Omega_grid(iomega)%Nstates
      !
      do i = 1,N_i
        !
        do j = 1,N_i
           !
           if (i==j) cycle 
           !
           NNAC_omega = NNAC_omega + 1
           !
           iNAC_omega(iomega,i,j) = NNAC_omega
           !
           NAC_omega_obj(NNAC_omega)%ilevel = i
           NAC_omega_obj(NNAC_omega)%omegai  = omegai
           NAC_omega_obj(NNAC_omega)%iomega  = iomega
           !
           NAC_omega_obj(NNAC_omega)%jlevel = j
           NAC_omega_obj(NNAC_omega)%omegaj  = omegai
           NAC_omega_obj(NNAC_omega)%jomega  = iomega
           !
        enddo
        !
      enddo
      !
    enddo
    !
  end subroutine NAC_omega_create


  !
  ! Objects for the DBOC-like term hbar^2/(2mu) (A A^T)_ij, A = U^T dU/dr, in the Omega representation.
  ! For two states with the same Omega, A A^T is diagonal; for more states the off-diagonal elements
  ! (i/=j, same Omega) are also needed.
  !
  subroutine Diab_omega_create(NDiab_omega,onlycount)
    !
    implicit none
    !
    integer(ik),intent(inout) :: NDiab_omega
    !
    logical,intent(in) :: onlycount
    integer(ik)  :: i,j
    real(rk)     :: omegai
    integer(ik)  :: iomega,N_i
    !
    NDiab_omega = 0
    !
    if (nestates==0) return
    !
    do iomega=1,Nomegas
      !
      omegai = Omega_grid(iomega)%omega
      !
      N_i = Omega_grid(iomega)%Nstates
      !
      if (N_i<2) cycle
      !
      do i = 1,N_i
        do j = 1,N_i
          !
          ! off-diagonal elements vanish for two states
          !
          if (N_i==2.and.i/=j) cycle
          !
          NDiab_omega = NDiab_omega + 1
          !
          if (onlycount) cycle
          !
          iDiab_omega(iomega,i,j) = NDiab_omega
          !
          Diab_omega_obj(NDiab_omega)%ilevel = i
          Diab_omega_obj(NDiab_omega)%omegai  = omegai
          Diab_omega_obj(NDiab_omega)%iomega  = iomega
          !
          Diab_omega_obj(NDiab_omega)%jlevel = j
          Diab_omega_obj(NDiab_omega)%omegaj  = omegai
          Diab_omega_obj(NDiab_omega)%jomega  = iomega
          !
        enddo
      enddo
      !
    enddo
    !
  end subroutine Diab_omega_create

   
  !
  subroutine Dipole_omega_create(NDipole_omega,onlycount)
    !
    implicit none
    !
    integer(ik),intent(inout) :: NDipole_omega
    !
    logical,intent(in) :: onlycount
    integer(ik)  :: iDipole
    integer(ik)  :: i,j,istate_,jstate_
    real(rk)     :: spini_,spinj_,omegai,omegaj
    real(rk)     :: sigmai,sigmaj,omegai_,omegaj_
    integer(ik)  :: ilambda_,jlambda_,iomega,jomega,N_i,N_j
    integer(ik)  :: ipermute,multi,multj,imulti,jmulti
    type(fieldT),pointer       :: field
    logical :: dipole_present
    character(len=cl) :: char_name
    !
    NDipole_omega = 0
    !
    if (Ndipoles==0) return
    !
    do iomega=1,Nomegas
      !
      omegai = Omega_grid(iomega)%omega
      !
      N_i = Omega_grid(iomega)%Nstates
      !
      do jomega=1,Nomegas
        !
        omegaj = Omega_grid(jomega)%omega
        !
        if ( abs(nint(omegai-omegaj))>1 ) cycle
        !
        dipole_present = .false.
        !
        loop_Dipole : do iDipole = 1,Ndipoles
          !
          field => dipoletm(iDipole)
          !
          ! Dipole is only for Lambda=+/-1,0
          !
          do ipermute  = 0,1
            !
            if (ipermute==0) then
              !
              istate_ = field%istate ; ilambda_ = field%lambda  ; spini_ = field%spini
              jstate_ = field%jstate ; jlambda_ = field%lambdaj ; spinj_ = field%spinj
              !
            else  ! permute
              !
              jstate_ = field%istate ; jlambda_ = field%lambda  ; spinj_ = field%spini
              istate_ = field%jstate ; ilambda_ = field%lambdaj ; spini_ = field%spinj
              !
            endif
            !
            ! however the permutation makes sense only when for non diagonal <State,Lambda,Spin|F|State',Lambda',Spin'>
            ! otherwise it will cause a double counting:
            !
            if (ipermute==1.and.istate_==jstate_.and.ilambda_==jlambda_) cycle
            !
            !
            multi = nint(2.0_rk*spini_+1.0_rk)
            !
            sigmai = -spini_-1.0_rk
            do imulti = 1,multi
              !
              sigmai = sigmai + 1.0_rk
              omegai_ = real(ilambda_,rk)+sigmai
              !
              multj = nint(2.0_rk*spinj_+1.0_rk)
              sigmaj = -spinj_-1.0_rk
              do jmulti = 1,multj
                !
                sigmaj = sigmaj + 1.0_rk
                omegaj_ = real(jlambda_,rk)+sigmaj
                !
                if (nint(omegai_-omegai)==0.and.nint(omegaj_-omegaj)==0) then
                  dipole_present = .true. 
                  exit loop_Dipole
                endif
                !
              enddo
              !
            enddo
            !
          enddo
          !
        enddo loop_Dipole
        !
        if (.not.dipole_present) cycle 
        !
        do i = 1,N_i
          !
          N_j = Omega_grid(jomega)%Nstates
          !
          do j = 1,N_j
            !
            NDipole_omega = NDipole_omega + 1
            !
            iDipole_omega(iomega,jomega,i,j) = NDipole_omega
            !
            if (.not.onlycount) then
              !
              Dipole_omega_obj(NDipole_omega)%ilevel  = i
              Dipole_omega_obj(NDipole_omega)%omegai  = omegai
              Dipole_omega_obj(NDipole_omega)%iomega  = iomega
              !
              Dipole_omega_obj(NDipole_omega)%jlevel  = j
              Dipole_omega_obj(NDipole_omega)%omegaj  = omegaj
              Dipole_omega_obj(NDipole_omega)%jomega  = jomega
              !
              write(char_name,"('Dip ',i3,',',i3)") iomega,jomega  
              Dipole_omega_obj(NDipole_omega)%name = trim(char_name)            
              !
            endif
            !
          enddo
          !
        enddo
        !
      enddo
      !
    enddo
    !
  end subroutine Dipole_omega_create  
  

  subroutine Brot_omega_create(NBrot_omega,onlycount)
    !
    implicit none
    !
    integer(ik),intent(inout) :: NBrot_omega
    !
    logical,intent(in) :: onlycount
    integer(ik)  :: i,j
    real(rk)     :: omegai
    integer(ik)  :: iomega,N_i
    !
    NBrot_omega = 0
    !
    if (nestates==0) return
    !
    if (onlycount) then
       !
       do iomega=1,Nomegas
         !
         omegai = Omega_grid(iomega)%omega
         !
         N_i = Omega_grid(iomega)%Nstates
         !
         do i = 1,N_i
           do j = 1,N_i
             !do iKin = 1,nestates
                NBrot_omega = NBrot_omega + 1
             !enddo
           enddo
         enddo
       enddo
       !
       return
       !
    endif    
    !
    do iomega=1,Nomegas
      !
      omegai = Omega_grid(iomega)%omega
      !
      N_i = Omega_grid(iomega)%Nstates
      !
      do i = 1,N_i
        !
        do j = 1,N_i
          !
          !do iKin = 1,nestates
              !
              NBrot_omega = NBrot_omega + 1
              !
              iBrot_omega(iomega,i,j) = NBrot_omega
              !
              Brot_omega_obj(NBrot_omega)%ilevel = i
              Brot_omega_obj(NBrot_omega)%omegai  = omegai
              Brot_omega_obj(NBrot_omega)%iomega  = iomega
              !
              Brot_omega_obj(NBrot_omega)%jlevel = j
              Brot_omega_obj(NBrot_omega)%omegaj  = omegai
              Brot_omega_obj(NBrot_omega)%jomega  = iomega
              !
          !enddo
          !
        enddo
        !
      enddo
      !
    enddo
    !
  end subroutine Brot_omega_create

  !
  subroutine schmidt_orthogonalization(dimen,nroots,mat)
    !
    integer(ik),intent(in) :: dimen,nroots
    real(rk),intent(inout) :: mat(dimen,dimen)
    integer(ik) :: ielem,jelem
    real(rk)   :: cross_prod,factor
    !
    do ielem =  1,nroots
      !
      cross_prod = sum(mat(:,ielem)**2)
      !
      factor = 1.0_rk/sqrt(cross_prod)
      !
      mat(:,ielem) = mat(:,ielem)*factor
      !
      !$omp parallel do private(jelem,cross_prod) shared(mat) schedule(dynamic)
      do jelem = ielem+1,nroots
        !
        cross_prod = sum(mat(:,ielem)*mat(:,jelem))
        !
        cross_prod = -cross_prod
        !
        mat(:,jelem) = mat(:,jelem)+mat(:,ielem)*cross_prod
        !
      enddo
      !$omp end parallel do
      !
    enddo
    !
  end subroutine schmidt_orthogonalization

!
! integration with Simpson rules
!
  function simpsonintegral_rk(npoints,f) result (si)
    integer(ik),intent(in) :: npoints
    !
    real(rk),intent(in) :: f(0:npoints)
    !
    real(rk) :: si
    !
    integer(ik) :: i
    !
    real(rk) ::  feven,fodd,f0,fmax,h
    !
    h = 1.0_rk
    !xmax/real(Npoints,kind=rk)  !   integration step, it is already inlcuded
    feven=0
    fodd =0
    f0   =f(0)
    fmax =f(Npoints)

    !
    !  sum of odd and even contributions
    !
    do i = 1,npoints-2,2
      fodd   = fodd  + f(i  )
      feven  = feven + f(i+1)
    enddo
    !
    fodd   = fodd  + f(npoints-1)
    !
    si =  h/3.0_rk*( 4.0_rk*fodd + 2.0_rk*feven + f0 + fmax)

  end function  simpsonintegral_rk

!
! integration with Simpson rules
!
  function simpsonintegral_ark(npoints,f) result (si)
    integer(ik),intent(in) :: npoints
    !
    real(ark),intent(in) :: f(0:npoints)
    !
    real(rk) :: si
    !
    integer(ik) :: i
    !
    real(ark) ::  feven,fodd,f0,fmax,h
    !
    h = 1.0_ark
    !xmax/real(Npoints,kind=rk)  !   integration step, it is already inlcuded
    feven=0
    fodd =0
    f0   =f(0)
    fmax =f(Npoints)

    !
    !  sum of odd and even contributions
    !
    do i = 1,npoints-2,2
      fodd   = fodd  + f(i  )
      feven  = feven + f(i+1)
    enddo
    !
    fodd   = fodd  + f(npoints-1)
    !
    si =  h/3.0_ark*( 4.0_rk*fodd + 2.0_ark*feven + f0 + fmax)

  end function  simpsonintegral_ark

  !

  function three_j(a,b,c,al,be,ga)

    real(rk) :: three_j
    real(rk),intent(in) :: a,b,c,al,be,ga
    !
    integer(ik):: newmin,newmax,new,iphase
    real(rk)   :: clebsh,minus
    real(rk)   :: term,term1,term2,term3,summ,dnew,term4,term5,term6,delta_log,term16,termlog
    real(rk),parameter :: one = 1.0_rk

    three_j=0
    !
    !     (j1+j2).ge.j and j.ge.abs(a-b)    -m=m1+m2    j1,j2,j.ge.0
    !     abs(m1).le.j1    abs(m2).le.j2   abs(m).le.j
    !
    if(c.gt.a+b) return
    if(c.lt.abs(a-b)) return
    if(a.lt.0.or.b.lt.0.or.c.lt.0) return
    if(a.lt.abs(al).or.b.lt.abs(be).or.c.lt.abs(ga)) return
    if(-1.0_rk*ga.ne.al+be) return
    !
    !
    !     compute delta(abc)
    !
    !     delta=sqrt(fakt(a+b-c)*fakt(a+c-b)*fakt(b+c-a)/fakt(a+b+c+1.0_rk))
    !
    delta_log = faclog(a+b-c)+faclog(a+c-b)+faclog(b+c-a)-faclog(a+b+c+one)
    !
    ! delta=sqrt(exp(delta_log))
    !
    !
    !term1=fakt(a+al)*fakt(a-al)
    !term2=fakt(b-be)*fakt(b+be)
    !term3=fakt(c+ga)*fakt(c-ga)
    !
    !term=sqrt( (2.0_rk*c+1.0_rk)*term1*term2*term3 )
    !
    term1=faclog(a+al)+faclog(a-al)
    term2=faclog(b-be)+faclog(b+be)
    term3=faclog(c+ga)+faclog(c-ga)
    !
    termlog = ( term1+term2+term3+delta_log )*0.5_rk
    !
    term=sqrt( 2.0_rk*c+1.0_rk )
    !
    !
    !     now compute summation term
    !
    !     sum to get summation in eq(2.34) of brink and satchler.  sum until
    !     a term inside factorial goes negative.  new is index for summation
    !     now find what the range of new is.
    !
    !
    newmin=nint(max((a+be-c),(b-c-al),0.0_rk))
    newmax=nint(min((a-al),(b+be),(a+b-c)))
    !
    !
    summ=0
    !
    !
    do new=newmin,newmax
      !
      dnew=real(new,rk)
      !
      term4=faclog(a-al-dnew)+faclog(c-b+al+dnew)
      term5=faclog(b+be-dnew)+faclog(c-a-be+dnew)
      term6=faclog(dnew)+faclog(a+b-c-dnew)
      !
      term16=termlog-(term4+term5+term6)
      !
      summ=summ+(-1.0_rk)**new*exp(term16)
      !
    enddo
    !
    !     so clebsch-gordon <j1j2m1m2ljm> is clebsh
    !
    clebsh=term*summ ! /sqrt(10.0_rk)
    !
    !     convert clebsch-gordon to three_j
    !
    iphase=nint(a-b-ga)
    minus = -1.0_rk
    if (mod(iphase,2).eq.0) minus = 1.0_rk
    three_j=minus*clebsh/term
    !
    !  threej=(-1.0_rk)**(iphase)*clebsh/sqrt(2.0_rk*c+1.0_rk)
    !
  end function three_j
  !
  !
  ! calculate factorial by log function
  !
  function faclog(a)   result (v)
    real(rk),intent(in) ::  a
    real(rk)            :: v
    integer(ik) k,j
    !
    k=nint(a)
    !
    v = factorials_lookup(k)
    !
    !v = 0
    !if(k>=2) then
    !  do j=2,k
    !    v=v+log(real(j,rk))
    !  enddo
    !endif
    !
  end function faclog
  !
  subroutine setup_factorials_lookup(jmax)
    !
    real(rk),intent(in) :: jmax
    integer(ik) :: j, jmax_upper,Nsize
    !
    jmax_upper = nint(jmax)*2
    Nsize= 2*jmax_upper+1
    !
    allocate(factorials_lookup( 0 : Nsize))
    !
    factorials_lookup = 0 ! for 0!, 1!
    if (jmax_upper>=2) then
      do j = 2, Nsize
        factorials_lookup(j) = factorials_lookup(j-1) + log(real(j,rk))
      enddo
    endif
    !
  end subroutine setup_factorials_lookup
  !

  subroutine compute_vib_integrals(totalroots)
    
     integer(ik),intent(in) :: totalroots
     integer(ik) :: iobject,iterm,Nmax,alloc,ilevel,jlevel
     type(fieldT),pointer      :: field

      Loop_objects : do iobject = 1,Nobjects
        !
        ! each field type constits of Nmax terms
        !
        Nmax = fieldmap(iobject)%Nfields
        !
        do iterm = 1,Nmax
          !
          select case (iobject)
            !
          case default 
            cycle Loop_objects
          case (Nobjects-5)
            field => magnetrot(iterm)
          case (Nobjects-4)
            field => magnetictm(iterm)
          case (Nobjects-3)
            field => quadrupoletm(iterm)
          case (Nobjects-2)
            field => abinitio(iterm)
          case (Nobjects)
            field => dipoletm(iterm)
          end select
          !
          ! check if the field wass not allocated at previous call to prevent multiple allocations
          !
          if (.not.fields_allocated) then
            allocate(field%matelem(totalroots,totalroots),stat=alloc)
            call ArrayStart(field%name,alloc,size(field%matelem),kind(field%matelem))
          endif
          !
          field%matelem = 0
          !
          !$omp parallel do private(ilevel,jlevel) schedule(guided)
          do ilevel = 1,totalroots
            do jlevel = 1,ilevel
              !
              field%matelem(ilevel,jlevel)  = &
                        sum(vibrational_contrfunc(:,ilevel)*(field%gridvalue(:))*vibrational_contrfunc(:,jlevel))
              !
              field%matelem(jlevel,ilevel) = field%matelem(ilevel,jlevel)
              !
              !
            enddo
          enddo
          !
        enddo
        !
      enddo  Loop_objects 
      !
  end subroutine compute_vib_integrals 



  !
  ! read-write the matrix elements of the external field (e.g. dipole): 
  ! all actions
  !
  subroutine check_point_dipoles(action,iverbose,Ntotal)

   character(len=*), intent(in)      :: action ! 'SAVE' or 'READ'
   integer(ik),intent(in)            :: iverbose
   integer(ik),intent(inout)         :: Ntotal ! size of the contracted basis set
   !
   call TimerStart('check_point_dipoles')
   select case (action)
     case default
       write (out,"(' check_point_dipoles - action ',a,' is not valid')") trim(action)
       stop 'check_point_dipoles - bogus command'
     case ('SAVE','save')
       call checkpointSave(Ntotal)
     case ('CLOSE','close')
       call checkpointClose
     case ('READ','read')
       call checkpointRestore(Ntotal)
   end select
   call TimerStop('check_point_dipoles')

   contains 

   !
   subroutine checkpointSave(Ntotal)
     !
     integer(ik),intent(in) :: Ntotal
     character(len=cl)  :: unitfname,file
     integer(ik)        :: chkptIO,iterm
        !
        unitfname ='External field: contrvib matrix elements'
        call IOStart(trim(unitfname),chkptIO)
        !
        file = 'external.chk'
        !
        open(chkptIO,form='unformatted',action='write',status='replace',file=file) 
        !
        write(chkptIO) 'external-field/start'
        !
        write(chkptIO) Ntotal,Ndipoles
        !
        do iterm = 1,Ndipoles
          !
          write(chkptIO) iterm
          !
          write(chkptIO) dipoletm(iterm)%matelem
          !
        enddo
        !
        write(chkptIO) Ntotal,nMagneticDipoles
        !
        do iterm = 1,nMagneticDipoles
          !
          write(chkptIO) iterm
          !
          write(chkptIO) magnetictm(iterm)%matelem
          !
        enddo
        !
        write(chkptIO) Ntotal,nMagneticRotDipoles
        !
        do iterm = 1,nMagneticRotDipoles
          !
          write(chkptIO) iterm
          !
          write(chkptIO) magnetrot(iterm)%matelem
          !
        enddo
        !
        write(chkptIO) Ntotal,nQuadrupoles
        !
        do iterm = 1,nQuadrupoles
          !
          write(chkptIO) iterm
          !
          write(chkptIO) quadrupoletm(iterm)%matelem
          !
        enddo
        !
        write(chkptIO) 'external-field/end'
        !
        close(chkptIO,status='keep')
        !
   end subroutine checkpointSave
   !
   !
   subroutine checkpointRestore(Ntotal)
 
     integer(ik),intent(out) :: Ntotal
     character(len=cl)  :: unitfname,file,buf
     integer(ik)        :: chkptIO,iterm,Ntotal_,Ndipoles_,iterm_,alloc,&
                           nMagneticDipoles_,nMagneticRotDipoles_,nQuadrupoles_
        !
        unitfname ='External field: contrvib matrix elements'
        call IOStart(trim(unitfname),chkptIO)
        !
        file = 'external.chk'
        !
        open(chkptIO,form='unformatted',action='read',position='rewind',status='old',file=file) 
        !
        read(chkptIO) buf(1:20)
        !
        if (buf(1:20)/='external-field/start') then
          write (out,"(' Checkpoint file ',a,' has bogus header: ',a)") file, buf(1:20)
          stop 'check_point_external_read - bogus file format'
        end if
        !
        read(chkptIO) Ntotal_,Ndipoles_
        !
        if (Ndipoles_/=Ndipoles) then
          write (out,"(' Ndipoles stored ',i5,' is inconcistent with actual values',i5,': wrong checkpoint?')") Ndipoles_,Ndipoles
          stop 'check_point_external_read - check Ndipoles'
        end if
        !
        do iterm = 1,Ndipoles
          !
          read(chkptIO) iterm_
          !
          if (iterm_/=iterm) then
            write (out,"(' iterm (stored) ',i8,' /= iterm (actual): wrong checkpoint?',i8)") iterm_,iterm
            stop 'check_point_external_read - bogus header iterm (wrong checkpoint?)'
          end if
          !
          allocate(dipoletm(iterm)%matelem(Ntotal_,Ntotal_),stat=alloc)
          call ArrayStart(dipoletm(iterm)%name,alloc,size(dipoletm(iterm)%matelem),kind(dipoletm(iterm)%matelem))
          !
          read(chkptIO) dipoletm(iterm)%matelem
          !
        enddo
        !
        read(chkptIO) Ntotal_,nMagneticDipoles_
        !
        if (nMagneticDipoles_/=nMagneticDipoles) then
          write (out,"(' nMagneticDipoles stored ',i8,' is inconcistent with actual values',i8,': wrong checkpoint?')") &
                        nMagneticDipoles_,nMagneticDipoles
          stop 'check_point_external_read - check nMagneticDipoles'
        end if
        !
        do iterm = 1,nMagneticDipoles
          !
          read(chkptIO) iterm_
          !
          if (iterm_/=iterm) then
            write (out,"(' iterm (stored) ',i8,' /= iterm (actual): wrong checkpoint?',i8)") iterm_,iterm
            stop 'check_point_external_read - bogus header iterm (wrong checkpoint?)'
          end if
          !
          allocate(magnetictm(iterm)%matelem(Ntotal_,Ntotal_),stat=alloc)
          call ArrayStart(magnetictm(iterm)%name,alloc,size(magnetictm(iterm)%matelem),kind(magnetictm(iterm)%matelem))
          !
          read(chkptIO) magnetictm(iterm)%matelem
          !
        enddo
        !
        read(chkptIO) Ntotal_,nMagneticRotDipoles_
        !
        if (nMagneticRotDipoles_/=nMagneticRotDipoles) then
          write (out,"(' nMagneticRotDipoles stored ',i8,' is inconcistent with actual values',i8,': wrong checkpoint?')") &
                        nMagneticRotDipoles_,nMagneticRotDipoles
          stop 'check_point_external_read - check nMagneticRotDipoles'
        end if
        !
        do iterm = 1,nMagneticRotDipoles
          !
          read(chkptIO) iterm_
          !
          if (iterm_/=iterm) then
            write (out,"(' iterm (stored) ',i8,' /= iterm (actual): wrong checkpoint?',i8)") iterm_,iterm
            stop 'check_point_external_read - bogus header iterm (wrong checkpoint?)'
          end if
          !
          allocate(magnetrot(iterm)%matelem(Ntotal_,Ntotal_),stat=alloc)
          call ArrayStart(magnetrot(iterm)%name,alloc,size(magnetrot(iterm)%matelem),kind(magnetrot(iterm)%matelem))
          !
          read(chkptIO) magnetrot(iterm)%matelem
          !
        enddo
        !
        read(chkptIO) Ntotal_,nQuadrupoles_
        !
        if (nQuadrupoles_/=nQuadrupoles) then
          write (out,"(' nMagneticRotDipoles stored ',i8,' is inconcistent with actual values',i8,': wrong checkpoint?')") &
                        nQuadrupoles_,nQuadrupoles
          stop 'check_point_external_read - check nQuadrupoles'
        end if
        !
        do iterm = 1,nQuadrupoles
          !
          read(chkptIO) iterm_
          !
          if (iterm_/=iterm) then
            write (out,"(' iterm (stored) ',i8,' /= iterm (actual): wrong checkpoint?',i8)") iterm_,iterm
            stop 'check_point_external_read - bogus header iterm (wrong checkpoint?)'
          end if
          !
          allocate(quadrupoletm(iterm)%matelem(Ntotal_,Ntotal_),stat=alloc)
          call ArrayStart(quadrupoletm(iterm)%name,alloc,size(quadrupoletm(iterm)%matelem),kind(quadrupoletm(iterm)%matelem))
          !
          read(chkptIO) quadrupoletm(iterm)%matelem
          !
        enddo
        !
        read(chkptIO) buf(1:18)
        !
        if (buf(1:18)/='external-field/end') then
          write (out,"(' Checkpoint file ',a,' has bogus footer: ',a)") file, buf(1:18)
          stop 'check_point_external_read - bogus file footer'
        end if
        !
        Ntotal = Ntotal_
        !
        close(chkptIO,status='keep')
        !
   end subroutine checkpointRestore

   subroutine checkpointClose
     !
     character(len=cl)  :: unitfname
     integer(ik)        :: chkptIO
     !
     ! we simply close this one
     !
     unitfname ='Eigenvectors in the contracted represent'
     call IOStart(trim(unitfname),chkptIO)
     !
     close(chkptIO,status='keep') 
     !
     unitfname ='Quantum numbers of the eigensolution'
     call IOStart(trim(unitfname),chkptIO)
     !
     close(chkptIO,status='keep') 
     !
   end subroutine checkpointClose

  end subroutine check_point_dipoles


  subroutine check_point_basis_set(action,iverbose,TotalRoots)

   character(len=*), intent(in)      :: action ! 'SAVE' or 'READ'
   integer(ik),intent(in)            :: iverbose
   integer(ik),intent(out) :: TotalRoots ! size of the contracted basis set
   !type(quantaT),intent(in),optional :: icontr(:)
   !
   call TimerStart('check_point_basis_set')
   select case (action)
     case default
       write (out,"(' check_point_basis_set - action ',a,' is not valid')") trim(action)
       stop 'check_point_basis_set - bogus command'
     case ('READ','read')
       !
       call checkpointBasisRestore(TotalRoots)
       !
   end select
   call TimerStop('check_point_basis_set')

   contains 


   subroutine checkpointBasisRestore(TotalRoots)
     !
     integer(ik),intent(out)   :: TotalRoots
     integer(ik)        :: npoints_,istate,i,n,v,vibunit,totalroots_,alloc,ngrid,k
     real(rk)           :: energy
     character(len=cl)  :: filename,ioname,name
     character(len=cl)  :: string1,string2
        !
      filename =  trim(job%eigenfile%vectors)//'_vib.chk'
      write(ioname, '(a, i4)') 'Contracted vib basis set on the grid'
      call IOstart(trim(ioname),vibunit)
      open(unit = vibunit, action = 'read',status='old' , file = filename)
      !
      read(vibunit,*) string1(1:10),string2(1:1),totalroots_
      read(vibunit,*) string1(1:8),string2(1:1),npoints_
      !
      if ( npoints_/=grid%npoints ) then
         write(out,"('Error checkpointBasisRestore: inconsisten grid-npoints stored:',2I8)") npoints_,grid%npoints
         stop "Error checkpointBasisRestore: inconsisten grid-npoints stored"
      endif
      !
      totalroots = totalroots_
      !
      !allocate(contrenergy(ngrid*Nestates),stat=alloc)
      !call ArrayStart('contrenergy',alloc,size(contrenergy),kind(contrenergy))
      !
      allocate(vibrational_contrfunc(grid%npoints,totalroots),stat=alloc)
      call ArrayStart('vibrational_contrfunc',alloc,1_ik,kind(vibrational_contrfunc),size(vibrational_contrfunc,kind=hik))
      !
      do i = 1,totalroots
        !istate = icontrvib(i)%istate 
        ! ('i5,f18.6,3x,2i4,3x,a')
        read(vibunit,*) n,energy,istate,v,name  
        !
        !icontrvib(i)%istate =  istate
        !icontrvib(i)%v = v   
        !contrenergy(i) = energy
        !
        if (i/=n) then
           write(out,"('Error checkpointBasisRestore: inconsisten basis number :',2i8)") i,n
           stop "Error checkpointBasisRestore: inconsisten basis number"
        endif 
        !
        if ( trim(poten(istate)%name)/=trim(name) ) then
           write(out,"('Error checkpointBasisRestore: inconsisten sate name:',2a)") trim(poten(istate)%name),trim(name)
           stop "Error checkpointBasisRestore: inconsisten sate name"
        endif 
        !
        do k = 1,grid%npoints
          read(vibunit,*) vibrational_contrfunc(k,i)
        enddo
        !
      enddo
      !
      read(vibunit,"(a23)") string1(1:23)
      !
      if (string1(1:23)/="End of contracted basis") then 
        write(out,"(a)") 'checkpointBasisRestore: error illegal footer'
        stop "checkpointBasisRestore: error illegal footer"
      endif
      !
      close(vibunit,status='keep') 
      !
   end subroutine checkpointBasisRestore



  end subroutine check_point_basis_set

  subroutine check_point_eigenfunc(action,iverbose,nJ,Jval,Ntotal)

   character(len=*), intent(in)      :: action ! 'SAVE' or 'READ'
   integer(ik),intent(in)            :: iverbose,nJ
   real(rk),intent(in)               :: Jval(nJ)
   integer(ik),intent(inout) :: Ntotal 
   integer(ik) :: nJstored
   real(rk)    :: Jmin,Jmax
   !type(quantaT),intent(in),optional :: icontr(:)
   !
   call TimerStart('check_point_eigenvectors')
   select case (action)
     case default
       write (out,"(' check_point_eigenvectors - action ',a,' is not valid')") trim(action)
       stop 'check_point_eigenvectors - bogus command'
     case ('READ','read')
       call checkpointRestore_Eigenvalues(Ntotal,nJstored,Jmin,Jmax)
       call checkpointRestore(Ntotal,nJstored,Jmin,Jmax)
   end select
   call TimerStop('check_point_eigenvectors')


   contains 
   !
   !
   subroutine checkpointRestore(Ntotal,nJstored,Jmin,Jmax)
     !
     integer(ik),intent(in) :: Ntotal,nJstored
     real(rk),intent(in)    :: Jmin,Jmax
     integer(ik)        :: Ndimen,Nlevels,nestates_,npoints_,iunit,k,ilevel,irot,irrep,Nroots_,totalroots_
     integer(ik),parameter :: sl = 89
     character(len=sl)  :: string1,string2
     real(rk)           :: m1_,m2_,rmin_,rmax_,Jvalue,Jvalue_,jmin_,jmax_,Spin,Sigma,Omega,vect_
     integer(ik)        :: Nsizemax,alloc,N_,i,N,ipar,ipar_,total_roots,iState,v,Lambda,ivib,Ntotal_,ilevel_,iomega,nJ_,nJ
     character(len=cl)  :: poten_nam(nestates),filename,ioname
     logical      :: integer_spin = .false.
     type(quantaT),pointer  :: quanta_state
        !
        filename =  trim(job%eigenfile%vectors)//'_vectors.chk'
        write(ioname, '(a, i4)') 'Eigenvectors file '
        call IOstart(trim(ioname),iunit)
        open(unit = iunit, form='unformatted', action = 'read',status='old' , file = filename)
        !
        read(iunit) string1(1:22)
        !
        if (string1(1:22)/='eigenvectors-chk/start') then 
          write(out,"(a)") 'checkpointRestore_Eigenvalues: error illegal header'
          stop "checkpointRestore_Eigenvalues: error illegal header"
        endif
        !
        read(iunit) nJ_,Jmin_,Jmax_
        !
        if (nJ_/=nJstored.or.nint(Jmin_-Jmin)/=0.or.nint(Jmax_-Jmax)/=0) then
          write(out,"(a,1x,i8,1x,2f8.1,'<>',i8,1x,2f8.1)") 'checkpointRestore: Inconsistent nJs, Jmin,Jmax, in two eigen chks ',&
                      nJ_,Jmin_,Jmax_,nJstored,Jmin,Jmax
          stop "checkpointRestore: Inconsistent Inconsistent nJs, Jmin,Jmax, in two eigen chks"
          
        endif
        !
        ! Max number of Js for the current job:
        nJ = size(Jval)
        !
        Ntotal_ = 0
        !
        do irot  = 1,min(nJ_,nJ)
           !
           ! allocate the basis set descriptions
           !
           read(iunit) Ndimen
           !
           allocate(basis(irot)%icontr(Ndimen),stat=alloc)
           !
           do i = 1,Ndimen
             !
             read(iunit) &
                         basis(irot)%icontr(i)%istate,&
                         basis(irot)%icontr(i)%v,&
                         basis(irot)%icontr(i)%ilambda,&
                         basis(irot)%icontr(i)%spin,&
                         basis(irot)%icontr(i)%sigma,&
                         basis(irot)%icontr(i)%omega,&
                         basis(irot)%icontr(i)%iomega,&
                         basis(irot)%icontr(i)%ivib,&
                         basis(irot)%icontr(i)%ilevel
              !
           enddo 
           !
           read(iunit) string1(1:15)
           !
           if (string1(1:15)/='contr-basis/end') then 
             write(out,"(a,1x,i5,1x,i4)") 'checkpointRestore: error finishing the contr-basis', irot,irrep
             stop "checkpointRestore: error illegal ending"
           endif
           !
           do irrep = 1,sym%NrepresCs
             !
             Nlevels = eigen(irot,irrep)%Nlevels
             Jvalue = Jval(irot)
             !
             if (Nlevels<1) cycle
             !
             read(iunit)  Jvalue_,ipar_
             if (irrep/=ipar_) then
               write(out,"(a,1x,2i4)") 'checkpointRestore: Inconsistent irreps in contr-basis ', irrep,ipar_
               stop "checkpointRestore: Inconsistent irreps in contr-basis"
               
             endif
             if (nint(Jvalue_-Jvalue)/=0) then
               write(out,"(a,1x,2f8.1)") 'checkpointRestore: Inconsistent Jvals in contr-basis ', Jvalue_,Jvalue
               stop "checkpointRestore: Inconsistent Jvals in contr-basis"
               
             endif
             !
             if (eigen(irot,irrep)%Ndimen/=Ndimen) then
               write(out,"(a,1x,i5,1x,i4)") 'checkpointRestore: Inconsistent Ntotal in contr-basis for irot = ', irot
               stop "checkpointRestore: Inconsistent Ntotal in contr-basis"
               
             endif
             !
             do ilevel = 1,Nlevels
                !
                !quanta_state => eigen(irot,irrep)%quanta(ilevel)
                !
                read(iunit)  n_,eigen(irot,irrep)%vect(:,ilevel)
                !
                Ntotal_ = Ntotal_ + 1
                !
             enddo
             !
           enddo
        enddo
        !
        if (nJ_==nJ) then 
           !
           read(iunit) string1(1:20)
           !
           if (string1(1:20)/='eigenvectors-chk/end') then 
             write(out,"(a)") 'checkpointRestore: error illegal ending'
             stop "checkpointRestore: error illegal ending"
           endif
           !
           if (Ntotal/=Ntotal_) then 
             write(out,"(a)") 'checkpointRestore: inconsisten number of states with _values',Ntotal_,Ntotal
             stop "checkpointRestore: error inconsisten number of states"
           endif 
           !
        endif 
        !
        close(iunit,status='keep')
        !
   end subroutine checkpointRestore
   !
   subroutine checkpointRestore_Eigenvalues(Ntotal,nJ_,Jmin_,Jmax_)

     integer(ik),intent(out)   :: Ntotal,nJ_
     real(rk),intent(out)   :: Jmin_,Jmax_
     integer(ik)        :: Nroots_,totalroots_,nestates_,npoints_,iunit,k,ilevel,irot,irrep
     integer(ik),parameter :: sl = 89
     character(len=sl)  :: string1,string2
     real(rk)           :: m1_,m2_,rmin_,rmax_,Jvalue,Jvalue_
     integer(ik)        :: Nsizemax,alloc,N_,i,N,ipar,ipar_,total_roots,Nlevels,Ndimen,iroot,igamma
     character(len=cl)  :: poten_nam(nestates),filename,ioname
     type(quantaT),pointer  :: quanta_state
     character(len=130) :: fmt_ !format for I/O specification
        !
        filename =  trim(job%eigenfile%vectors)//'_values.chk'
        write(ioname, '(a, i4)') 'Eigenvalues file '
        call IOstart(trim(ioname),iunit)
        open(unit = iunit, action = 'read',status='old' , file = filename)
        !
        read(iunit,*) string1(1:8),string2(1:1), symbol1,symbol2
        read(iunit,*) string1(1:6),string2(1:1), m1_,m2_
        read(iunit,*) string1(1:6),string2(1:1), Nroots_
        read(iunit,*) string1(1:6),string2(1:1), totalroots_
        read(iunit,*) string1(1:7),string2(1:1), nestates_
        read(iunit,*) string1(1:8),string2(1:1), npoints_
        read(iunit,*) string1(1:6),string2(1:1), rmin_,rmax_
        read(iunit,*) string1(1:3),string2(1:1), nJ_
        read(iunit,*) string1(1:6),string2(1:1), Jmin_,Jmax_
        !
        read(iunit,*) (poten_nam(k),k =1,nestates)
        !
        ! Working Jmax cannot be larger than stored Jmax
        !
        if (intensity%j(2)>Jmax_) then
          write(out,"('Eigen-Read: Working Jmax is larger than stored Jmax: Updating to ',f8.1)") Jmax_
          intensity%j(2) = min(Jmax_,intensity%j(1))
        endif
        !
        allocate(eigen(nJ_,sym%NrepresCs),basis(nJ_),stat=alloc)
        if (alloc/=0) stop 'problem allocating eigen'
        !
        ! initialize the following fields
        do irot = 1,nJ_
          do irrep = 1,sym%NrepresCs
            eigen(irot,irrep)%Nlevels = 0
            eigen(irot,irrep)%Ndimen = 0
          enddo
        enddo
        !
        ! Now we count eigenvalues
        !
        write(fmt_,'(A,i0,a,a)') "(i12,1x,f17.",10,",1x,f8.1,1x,i4,",&
                      "1x,i4,1x,a10,1x,i7,1x,i2,1x,f8.1,1x,f8.1,1x,f8.1,1x,1x,i3,1x,i7,1x,L2,f12.5,g12.5)"
        !
        Ntotal = 0
        !
        do irot  = 1,nJ_
           do irrep = 1,sym%NrepresCs
             !
             read(iunit,*) Nlevels
             read(iunit,*) NDimen
             !
             if (Nlevels<1) cycle 
             !
             eigen(irot,irrep)%Nlevels = Nlevels
             eigen(irot,irrep)%Ndimen = Ndimen
             !
             allocate(eigen(irot,irrep)%vect(Ndimen,Nlevels),eigen(irot,irrep)%val(Nlevels), &
                      eigen(irot,irrep)%quanta(Nlevels),stat=alloc)
             call ArrayStart('eigens',alloc,size(eigen(irot,irrep)%vect),kind(eigen(irot,irrep)%vect))
             call ArrayStart('eigens',alloc,size(eigen(irot,irrep)%val),kind(eigen(irot,irrep)%val))
             !
             do ilevel = 1,Nlevels
                !
                quanta_state => eigen(irot,irrep)%quanta(ilevel)
                !
                !read(iunit,fmt_) & 
                read(iunit,*) & 
                   iroot,eigen(irot,irrep)%val(iroot),Jvalue_,igamma,quanta_state%istate,quanta_state%name,quanta_state%v,&
                   quanta_state%ilambda,quanta_state%sigma,quanta_state%omega,quanta_state%spin,quanta_state%imulti,&
                   quanta_state%ivib,quanta_state%bound,quanta_state%r_exp,quanta_state%epsilon
                   !
                ! The ZPE value can be obtained only for the first J in the J_list tau=1.
                ! Otherwise the value from input must be used.
                !
                if (irot==1.and.job%shift_to_zpe.and.iverbose/=0) then
                  !
                  if (irrep==1) then
                    job%ZPE = eigen(irot,irrep)%val(iroot)
                  endif
                  !
                  intensity%ZPE = job%ZPE
                  !
                endif
                !
                Ntotal = Ntotal + 1
                !
             enddo
             !
           enddo
        enddo
        !
        read(iunit,"(a18)") string1(1:18)
        !
        if (string1(1:18)/="End of eigenvalues") then 
          write(out,"(a)") 'checkpointRestore_Eigenvalues: error illegal ending'
          stop "checkpointRestore_Eigenvalues: error illegal ending"
        endif
        !
        close(iunit,status='keep')
        !
   end subroutine checkpointRestore_Eigenvalues
   !
  end subroutine check_point_eigenfunc 

   !
   !
   subroutine fingerprint(action,iverbose,chkptIO,Ntotal,Ntotalvib,nestates,Nspinorbits,Nlxly,Nl2)
    !
    character(len=*), intent(in) :: action ! 'read'  or 'write'
    integer(ik),intent(in) :: iverbose,chkptIO,nestates,Nspinorbits,Nlxly,Nl2
    integer(ik),intent(in) :: Ntotal ! size of the contracted basis set
    integer(ik),intent(in) :: Ntotalvib ! size of the vibrational basis subset
     !
     if (iverbose>=7) write(out,"(/'fingerprint/start')") 
     !
     select case (action)
       case default
         write (out,"(' fingerprint - action ',a,' is not valid')") trim(action)
         stop 'fingerprint - bogus command'
       case ('READ','read')
         call fingerprintRead
       case ('WRITE','write')
         call fingerprintWrite
     end select
     !
     if (iverbose>=7) write(out,"('fingerprint/stop')") 
     !
   contains 
     !
     subroutine fingerprintWrite
      !
      integer(ik)  :: imode,istate,iso,iL2,ilxly
      character(len=10) :: ifmt_modes,rfmt_atoms,rfmt_modes,rfmt_coords
      !
      write(chkptIO,"('Start Fingerprints')") 
      !
      !write(chkptIO,"(f8.1,'   <- Jrot, rotational angular momentum')") Jrot
      !
      write(chkptIO,"(a,'   Molecule')") job%molecule
      !
      write(chkptIO,"(4i7,'  <= Nestates,Nspinorbits,Nlxly,Nl2 ')") Nestates,Nspinorbits,Nlxly,Nl2 
      write(chkptIO,"(2i7,'  <= Ntotal,Ntotalvib ')") Ntotal,Ntotalvib 
      write(chkptIO,'(2f16.8,"  <= masses      ")')  m1,m2
      !
      write(chkptIO,'("Potentials: state, multi, lambda:  ")')
      do istate = 1,nestates
        write(chkptIO,'(3i6)')  istate,poten(istate)%multi,poten(istate)%lambda
      enddo
      !
      if (Nspinorbits>0) write(chkptIO,'("Spin-orbits: i,states, spins:  ")')
      do iso = 1,Nspinorbits
        write(chkptIO,'(3i6,2f6.1)')  iso,spinorbit(iso)%istate,spinorbit(iso)%jstate,spinorbit(iso)%spini,spinorbit(iso)%spinj
      enddo
      !
      if (Nlxly>0) write(chkptIO,'("Lxly: i,states, lambdas, spins:  ")')
      do ilxly = 1,Nlxly
        write(chkptIO,'(5i6,2f6.1)')  ilxly,lxly(ilxly)%istate,lxly(ilxly)%jstate,lxly(ilxly)%lambda,lxly(ilxly)%lambdaj,lxly(ilxly)%spini,lxly(ilxly)%spinj
      enddo
      !
      if (NL2>0) write(chkptIO,'("L2: i,states, spins:  ")')
      do iL2 = 1,NL2
        write(chkptIO,'(5i6,2f6.1)')  iL2,l2(iL2)%istate,l2(iL2)%jstate,l2(iL2)%spini,l2(iL2)%spinj
      enddo
      !
      write(chkptIO,"('End Fingerprints')") 
      !
    end subroutine fingerprintWrite
    !  
    subroutine fingerprintRead
      !
      integer(ik)  :: imode,PTorder_t,Nmodes_t,Natoms_t,Npolyads_t,jrot_t,Ntotal_,Ntotalvib_ 
      character(len=18) :: buf
      character(len=10) :: char_t
      !
      read(chkptIO,"(a18)") buf
      if (buf/='Start Fingerprints') then
        write (out,"(' fingerprintRead file has bogus header: ',a)") buf
        stop 'fingerprintRead - bogus file header'
      end if

      read(chkptIO,"(2i7)") Ntotal_,Ntotalvib_ 

      !
      !read(chkptIO,*)  f_t(1:Nmodes_t)
      !
      !if (any(abs(f_t(:)-trove%fdstep(:))>sqrt(small_))) then
      !  write (out,"(' fingerprintRead:  fdstep mismatch: ')")
      !  write (out,"(' fingerprintRead:  actual: ',40f18.8)") trove%fdstep(:)
      !  write (out,"(' fingerprintRead:  stored: ',40f18.8)") f_t(:)
      !  stop 'fingerprintRead - enercut mismatch'
      !end if
      !
      !read(chkptIO,*)  mass_t(1:Natoms_t)
      !
      !if (any(abs(mass_t(:)-trove%mass(:))>1e-7)) then
      !  write (out,"(' fingerprintRead:  mass mismatch: ')")
      !  write (out,"(' fingerprintRead:  actual: ',40f18.4)") trove%mass(:)
      !  write (out,"(' fingerprintRead:  stored: ',40f18.4)") mass_t(:)
      !  stop 'fingerprintRead - mass mismatch'
      !end if
      !
      read(chkptIO,"(a16)") buf(1:16)
      if (buf(1:16)/='End Fingerprints') then
        write (out,"(' fingerprintRead file has bogus footer: ',a)") buf
        stop 'fingerprintRead - bogus file footer'
      end if
      !
    end subroutine fingerprintRead
    !
   end subroutine fingerprint
  !
end module diatom_module
