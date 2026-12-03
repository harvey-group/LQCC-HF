subroutine read_infile(infile)
! Reads the job input file. Format: keyword-value pairs followed by
! the Cartesian geometry block. See sample input for the full format.
use constants
use molprops
implicit none

character(len=maxpath), intent(in) :: infile

character(len=20)   :: keyword
character(len=1)    :: flagchar
integer             :: i, ios

! --- Defaults (thresholds already initialised in molprops) ---
densup    = .false.
molden    = .true.
directscf = .false.
densityfit = .false.
uhf       = .false.
integralcheck = .false.
integraltiming = .false.
dfintcheck   = .false.
dfderivcheck = .false.
oederivcheck = .false.
gradient     = .false.
genconfig = .false.
lshft     = 0._dp
charge    = 0
mult      = 1
prtlevl   = 1

open(unit=8, file=infile, status='old', iostat=ios)
if (ios /= 0) then
   write(*,*) "Cannot open input file: ", trim(infile)
   stop
end if

! First line: number of atoms
read(8,*) natom
if (natom > maxat) then
   write(*,*) "Number of atoms exceeds maxat:", natom, maxat
   stop
end if

! Second line: job title
read(8,'(A)') title

! Keyword block: read until we hit the geometry
do
   read(8, *, iostat=ios) keyword
   if (ios /= 0) exit
   call to_upper(keyword)

   select case (trim(keyword))

   case ('USEDENSITYSUPGUESS')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      densup = (flagchar == 'y')

   case ('DIRECTSCF')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      directscf = (flagchar == 'y')

   case ('BENCHMARK')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      benchmark = (flagchar == 'y')

   case ('BENCHCHECK')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      benchcheck = (flagchar == 'y')

   case ('BENCHREPEAT')
      backspace(8)
      read(8,*) keyword, benchrepeat
      benchrepeat = max(1, benchrepeat)

   case ('INTEGRALCHECK')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      integralcheck = (flagchar == 'y')

   case ('DENSITYFIT')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      densityfit = (flagchar == 'y')

   case ('INTEGRALTIMING')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      integraltiming = (flagchar == 'y')

   case ('DFCHECK')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      dfintcheck = (flagchar == 'y')

   case ('DFDERIVCHECK')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      dfderivcheck = (flagchar == 'y')

   case ('OEDERIVCHECK')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      oederivcheck = (flagchar == 'y')

   case ('GRADIENT')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      gradient = (flagchar == 'y')

   case ('GENCONFIG')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      genconfig = (flagchar == 'y')

   case ('UHF')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      uhf = (flagchar == 'y')

   case ('CHARGE')
      backspace(8)
      read(8,*) keyword, charge

   case ('MULT')
      backspace(8)
      read(8,*) keyword, mult

   case ('LEVELSHIFT')
      backspace(8)
      read(8,*) keyword, lshft

   case ('ECONVTHR')
      backspace(8)
      read(8,*) keyword, econvthresh

   case ('PCONVTHR')
      backspace(8)
      read(8,*) keyword, pconvthresh

   case ('MAXITER')
      backspace(8)
      read(8,*) keyword, maxscfiter

   case ('INTTHRESH')
      backspace(8)
      read(8,*) keyword, intthresh

   case ('DUMPPAIRS')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      dumppairs = (flagchar == 'y')
   case ('DUMPRPQ')
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      dumprpq = (flagchar == 'y')

   case ('PRIMTHRESH')
      backspace(8)
      read(8,*) keyword, primpairthresh

   case ('PRINT')
      backspace(8)
      read(8,*) keyword, prtlevl

   case ('NCORE')
      ! Obsolete and ignored (older inputs still carry NCORE 0).

   case ('MOLDEN')
      ! RHF orbitals in Molden format (default Y; N e.g. for many-point production runs)
      backspace(8)
      read(8,*) keyword, flagchar
      call to_lower(flagchar)
      molden = (flagchar == 'y')

   case ('GEOMETRY')
      exit   ! geometry block follows immediately

   case default
      write(9,*) "Warning: unrecognised keyword ignored: ", trim(keyword)

   end select
end do

! Primitive-pair cutoff: unless PRIMTHRESH is given, it follows INTTHRESH.
! (The shell-pair cutoff always follows INTTHRESH; see cmpt2e_diag.)
if (primpairthresh < 0._dp) primpairthresh = primfactor * intthresh

! --- Geometry block ---
allocate(atlabels(natom), nuccharges(natom), atznumber(natom))
allocate(atcoords(natom,3), angcoords(natom,3))

write(9,*) "Atom labels, nuclear charge, coordinates (Angstrom):"
do i = 1, natom
   read(8,*) atlabels(i), angcoords(i,:)
   call to_lower(atlabels(i))
   call getnuccharge(atlabels(i), nuccharges(i), atznumber(i))
   write(9,'(A3,F5.1,3F12.6)') atlabels(i), nuccharges(i), angcoords(i,:)
end do
close(8)

atcoords = angcoords * bohr

! --- Derived spin/occupation quantities ---
! Auto-enable UHF if multiplicity > 1 or genconfig mode
if (mult > 1 .or. genconfig) uhf = .true.
sz = mult - 1
levshft = (lshft /= 0._dp)

! --- Occupation numbers ---
! nelec = nuclear charge sum - molecular charge
! For open-shell: nocca = (nelec + sz)/2, noccb = (nelec - sz)/2
! Consistency: nelec and sz must have the same parity (both even or both odd)
! --- Occupation numbers ---
! In GENCONFIG mode the geometry block may be absent (no molecule to run);
! occupation numbers are set per-element inside the genconfig driver.
if (.not. genconfig) then
   associate(nelec => sum(atznumber) - charge)
      if (nelec <= 0) then
         write(*,*) "Non-positive electron count; check CHARGE keyword."
         stop
      end if
      if (mod(nelec + sz, 2) /= 0) then
         write(*,'(A,I0,A,I0)') &
            "Inconsistent CHARGE/MULT: nelec=", nelec, ", sz=", sz
         stop
      end if
      if (uhf) then
         nocca = (nelec + sz) / 2
         noccb = (nelec - sz) / 2
         if (noccb < 0) then
            write(*,'(A,I0,A,I0)') &
               "More alpha electrons than total electrons: nocca=", nocca, ", nelec=", nelec
            stop
         end if
      else
         if (mod(nelec, 2) /= 0) then
            write(*,*) "Odd number of electrons in closed-shell (RHF) calculation."
            write(*,*) "Specify MULT or set UHF Y."
            stop
         end if
         nocc = nelec / 2
      end if
   end associate
end if

! --- Compatibility checks ---
if (uhf .and. directscf) then
   write(*,*) "Direct SCF is not supported for UHF. Use in-core mode."
   stop
end if
! --- Echo settings to output ---
write(9,*)
write(9,'(A,L1)')  "  Direct SCF:             ", directscf
write(9,'(A,L1)')  "  Density fitting:        ", densityfit
write(9,'(A,L1)')  "  UHF:                    ", uhf
write(9,'(A,L1)')  "  Integral check:         ", integralcheck
write(9,'(A,L1)')  "  Integral timing only:   ", integraltiming
write(9,'(A,L1)')  "  DF integral check:      ", dfintcheck
if (dfderivcheck) write(9,'(A,L1)')  "  DF derivative check:    ", dfderivcheck
if (oederivcheck) write(9,'(A,L1)')  "  1e derivative check:    ", oederivcheck
if (gradient) write(9,'(A,L1)')  "  Nuclear gradient:       ", gradient
write(9,'(A,L1)')  "  Generate atom configs:  ", genconfig
if (benchmark) then
   write(9,'(A,I3,A)') "  Benchmark:              T (", benchrepeat, " rebuilds per variant)"
   if (.not. directscf .or. uhf) then
      write(9,'(A)') "  WARNING: BENCHMARK is implemented for direct RHF only; ignored."
      benchmark = .false.
   end if
end if
if (benchcheck) then
   write(9,'(A)') "  Benchmark stub check:   T"
   if (.not. directscf .or. uhf) then
      write(9,'(A)') "  WARNING: BENCHCHECK is implemented for direct RHF only; ignored."
      benchcheck = .false.
   end if
end if
if (dumppairs) then
   write(9,'(A)') "  Shell-pair dump:        T (.pairs file)"
   if (.not. directscf .or. uhf) then
      write(9,'(A)') "  WARNING: DUMPPAIRS is implemented for direct RHF only; ignored."
      dumppairs = .false.
   end if
end if
if (dumprpq) then
   write(9,'(A)') "  R_PQ histograms:        T (.rpq file)"
   if (.not. directscf .or. uhf) then
      write(9,'(A)') "  WARNING: DUMPRPQ is implemented for direct RHF only; ignored."
      dumprpq = .false.
   end if
end if
write(9,'(A,L1)')  "  Density superposition:  ", densup
write(9,'(A,L1)')  "  Level shift:            ", levshft
if (levshft) write(9,'(A,F8.4)') "  Level shift value:      ", lshft
write(9,'(A,I4)')  "  Molecular charge:       ", charge
write(9,'(A,I4)')  "  Spin multiplicity:      ", mult
if (uhf) then
   write(9,'(A,I4)')  "  Alpha electrons:        ", nocca
   write(9,'(A,I4)')  "  Beta electrons:         ", noccb
else
   write(9,'(A,I4)')  "  Occupied orbitals:      ", nocc
end if
write(9,'(A,I4)')  "  Print level:            ", prtlevl
write(9,'(A,ES10.2)') "  Energy conv. threshold: ", econvthresh
write(9,'(A,ES10.2)') "  DIIS error conv. thresh:", pconvthresh
write(9,'(A,I4)')     "  Maximum SCF cycles:     ", maxscfiter
write(9,'(A,ES10.2)') "  Integral threshold:     ", intthresh
write(9,'(A,ES10.2)') "  Prim pair threshold:    ", primpairthresh
write(9,*)

end subroutine read_infile


subroutine to_lower(str)
! Convert string to lower case in place.
implicit none
character(*), intent(inout) :: str
integer :: i
do i = 1, len(str)
   select case (str(i:i))
   case ('A':'Z')
      str(i:i) = achar(iachar(str(i:i)) + 32)
   end select
end do
end subroutine to_lower


subroutine to_upper(str)
! Convert string to upper case in place.
implicit none
character(*), intent(inout) :: str
integer :: i
do i = 1, len(str)
   select case (str(i:i))
   case ('a':'z')
      str(i:i) = achar(iachar(str(i:i)) - 32)
   end select
end do
end subroutine to_upper


subroutine getnuccharge(lab, z, zint)
! Return nuclear charge z and atomic number zint for element label lab.
! Covers H through Kr (Z=1..36).
use constants
implicit none

character(len=2), intent(in)  :: lab
real(dp),         intent(out) :: z
integer,          intent(out) :: zint

integer, parameter :: nelement = 36
integer :: i
character(len=2)  :: pertab(nelement)

pertab = (/ "h ","he","li","be","b ","c ","n ","o ","f ","ne", &
            "na","mg","al","si","p ","s ","cl","ar",            &
            "k ","ca","sc","ti","v ","cr","mn","fe","co","ni","cu","zn", &
            "ga","ge","as","se","br","kr" /)

z    = 0._dp
zint = 0
do i = 1, nelement
   if (trim(lab) == trim(pertab(i))) then
      zint = i
      z    = real(i, dp)
      return
   end if
end do

write(*,*) "Element not recognised: ", lab
stop

end subroutine getnuccharge
