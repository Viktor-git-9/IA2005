! program stoc1-fft-IA05-distrib.f90 (26th October 2018).
! under GNU Lesse General Public License v3.0. on @GitHub.com
!
! Refer Ide and Aochi (JGR, 2005). doi:1O.1029/2004JB003591.
! See README file or related file.
! >ifort stoc1-fft-IA05-distrib.f90 ran1.f fourn-d.f kernel31s_05Avril.f (verified on Unix and Windows)
PROGRAM main
   use getResponse
   use writeArrays
   use makeDCmap
   use iniParams
   use DcCutter
   use renormalizeDcmap
   IMPLICIT NONE
!
   INTEGER nmax, ndata1, ndata2
   INTEGER npower, nscale, ixmax, itmx
   PARAMETER ( nmax = 256, nscale = 1, npower = 0, ixmax = nmax*nscale**npower ) ! nscale was 4, npower was 3
   PARAMETER ( itmx = 1500 )
   PARAMETER ( ndata1 = 2*nmax, ndata2 = 2*nmax ) ! why 4*nmax? to avoid aliasing in FFT?
   REAL(8), DIMENSION(:, :, :), ALLOCATABLE :: vel, vel2, &
      allRuptureTimes, allSlips, allOnplaneStresses, allSlipVelocities, startEndFieldData1, &
     startEndFieldData2, startEndFieldData3, startEndFieldData4 ! I made some new book-keeping arrays, to be written and exported to python
   REAL(8), DIMENSION(:, :), ALLOCATABLE :: tau0, tp, tr, & ! moved dcorg here!
      stress, sigma, w, a, tau, dc, dtau_offset, kernel_testline, &
      dc_full, dcorg, stressField
   REAL(8), DIMENSION(:), ALLOCATABLE :: x0, y0, rinis, smrate, smoment, allMw, eventMagnitudes, & 
           runawayChecks
   REAL(8) :: pi, mu, const, facbiem, facfft, &
      tp0, tr0, dc0, t0, dsreal, dtreal, coef, &
      p000, p000_offset, ker31s, ker32s, dtau, dsigma, alpha, &
      ds, dt, rad, r0, rini, xhypo, yhypo, &
      xo, yo, r0dum, dcdum, dcmax, dim, smo, mw, &
      t, piece1, piece1_offset, ans, offset, ans_offset, r_asperity, &
      kernelMemoryEstimate, boundary_threshold
   REAL :: ran1
   INTEGER, DIMENSION(:, :), ALLOCATABLE :: iv, irup
   INTEGER :: i, j, k, l, m, n, ndir, idata, ix, iy, &
      kmin, iter, kmax, itmx1, icheck, icheck2, icheck3, it, &
      ndense, nasp, idum, iscale, ihypo, isim, isim0, nhypo, &
      nmax2, ns, i0, j0, i1, j1, k1, nscale2, npower2, diffTime, &
      kernelDiffTime, isimMax, nargs, asperityCount, unit_out, &
      nbound_reached
   INTEGER :: ndata(2)
   INTEGER, DIMENSION(8) :: startTime, endTime, kernelStartTime, kernelEndTime
   complex(kind=kind(0d0)), allocatable :: &
      zdata(:), zans(:), zans_offset(:)
   !complex(kind=kind(0d0)), allocatable :: &
   !   zvel(:,:)!, zker(:,:)
   complex(4), allocatable :: zker(:,:)
   complex(4), allocatable :: zvel(:,:)
   EXTERNAL ker31s, ker32s, ran1
   !CHARACTER(*), PARAMETER :: savePath1 = '/home/viktor/Dokumente/Doktor/ENS_BRGM/Code/IA2005/Numerics_with_Fortran/output/' ! use this save path for the model output
   !CHARACTER(*), PARAMETER :: savePath2 = '/home/viktor/Dokumente/Doktor/ENS_BRGM/Code/IA2005/Numerics_with_Fortran/heterogeneity/' ! use this save path to store and load the Green's function kernel files once they are calculated
   CHARACTER*40 name2, name3, name4, name5, name6, name7, name8, name9, &
      name94, name95, name96, name97, name98, name99, dir, param_file, &
      name93, name92, name91, name90, name100
   CHARACTER*5  num, num2
   CHARACTER(len=50)  :: isimString, timeStepString
   CHARACTER(len=256) :: inputPath, outputPath
   CHARACTER(len=512) :: map_path
   CHARACTER(len=32) :: stress_mode
   CHARACTER(len=256) :: filenameMoment, filenameMomentrate, filenameMagnitude, filenameAllMagnitudes, & 
      filenameHetero, filenameX0, filenameY0, filenameRinis, filenameStress, filenameAllRunaways
   INTEGER :: m_case, n_case, n_asp, m_map
   INTEGER :: ix_case, iy_case, is, ix32, iy32
   LOGICAL :: flag
   INTEGER :: caseUnit, magUnit, checkUnit, mapSize
   INTEGER, DIMENSION(:), ALLOCATABLE :: ix_array, iy_array
   REAL(8) :: stress_value, crack_density
   LOGICAL :: early_stop, new_mode
   NAMELIST /case/ map_path, m_case, n_case, n_asp, stress_mode, &
                   stress_value, crack_density, early_stop

  nargs = command_argument_count()
  if (nargs < 2) then
    print *, "Usage: ./simulation <input_dir> <output_dir>"
    stop 1
  end if

! Say hello by printing system time
   write(*,*) "This works."
   call date_and_time(VALUES=startTime)
   write(*,*) 'Starting at', startTime(5), ':', startTime(6), ':', startTime(7)
!
! FIXED PARAMETER
!
   pi = acos(-1.0d0)
   facbiem = 2.0d0
   ds = 1.0d0 ! spatial grid size
   dt = ds/2 ! time step, default ds/facbiem = ds/2
   kmin = itmx/nscale
! for FFT
   facfft = 1.0d0/(ndata1*ndata2)
   ndata(1) = ndata1
   ndata(2) = ndata2
!
! OUTPUT DIRECTORY
!
   dir = '.'
   ndir = index(dir, ' ')-1
!
! SCALE-INDEPENDENT PARAMETER
!
   mu =  32.40d0! medium rigidity [GPa] Default value 32.40d0
   alpha = 6.0d0 ! P-wave velocity [km/s] Default value 6.0d0
   tp0 = 5.0d0 ! yield stress for slip weakening [MPa]
   tr0 = 0.0d0 ! residual stress [MPa]
   t0  = 3.0d0  ! initial stress [MPa] Default value 2.8 MPa.
   const = sqrt(3.0d0)/(4.0d0*pi)*mu ! some constant for conversion
!
! SCALING PARAMETER
! unit (mu) = mu [GPa]/tb[MPa] dc0[m]/ds [km] = 1 (whole product)
! dc0 should be normalized by 0.001 ds.
!
! INITIAL SETTING
   dc0 = 0.250d0*ds ! fracture energy [m], default 0.250*ds
   r0 = 5.6250d0*ds ! asperity radius [m], default 5.625*ds
   rini = 3.75d0*ds ! initialization radius [m], default 3.75*ds
   ndense = 4 ! density of asperity, default 4
   dim = -2.0 ! fractal dimension, default -2.0
   xhypo = (1+nmax)/2. ! hypocenter location at the center of the fault plane
   yhypo = (1+nmax)/2. ! hypocenter location at the center of the fault plane
   boundary_threshold = 0.1

! Allocations
   ALLOCATE( vel(nmax, nmax, 0:itmx), vel2(nmax, nmax, 0:itmx), &
      allRuptureTimes(nmax, nmax, 0:itmx), allSlips(nmax, nmax, 0:itmx), &
      allOnplaneStresses(nmax, nmax, 0:itmx), allSlipVelocities(nmax, nmax, 0:itmx), &
      startEndFieldData1(nmax, nmax, 2), startEndFieldData2(nmax, nmax, 2), startEndFieldData3(nmax, nmax, 2), &
      startEndFieldData4(nmax, nmax, 2))
   ALLOCATE(tau0(nmax, nmax),     tp(nmax, nmax),   dc(nmax, nmax), &
      stress(nmax, nmax),     tr(nmax, nmax),    a(nmax, nmax), &
      sigma(nmax, nmax),      w(nmax, nmax), &
      iv(nmax, nmax),   irup(nmax, nmax),  tau(nmax, nmax), dtau_offset(nmax, nmax), &
      kernel_testline(nmax, nmax), stressField(nmax, nmax) )
   ALLOCATE( smrate(0:itmx), smoment(0:itmx), allMw(0:itmx) )
   ALLOCATE( dcorg(ixmax, ixmax) )
   ALLOCATE(zdata(ndata1*ndata2), zans(ndata1*ndata2))
   ALLOCATE(zvel(ndata1*ndata2, itmx), zker(ndata1*ndata2, itmx))
   !ALLOCATE(x0(1), y0(1), rinis(1)) ! array for loading the x0/y0 coordinates of hypocenters from files. Same size as x0 from Hideo&Aochi (2005), 16348x1

! READ FROM INPUT FILE
   write(*,*) "Now reading from input files"
   call get_command_argument(1, inputPath)
   call get_command_argument(2, outputPath)
   IF (len_trim(outputPath) > 0) THEN
      IF (outputPath(len_trim(outputPath):len_trim(outputPath)) /= '/') &
         outputPath = trim(outputPath)//'/'
   END IF

   !IF (len_trim(inputPath) > 0) THEN
   !   IF (inputPath(len_trim(inputPath):len_trim(inputPath)) /= '/') &
   !      inputPath = trim(inputPath)//'/'
   !END IF


   INQUIRE(file=trim(inputPath)//"/case.nml", exist=new_mode)
   write(*,*) "New mode:", new_mode
   write(*,*) trim(inputPath)//"/case.nml"
   write(*,*) outputPath
   write(*,*) new_mode
   write(*,*) asperityCount

   IF (new_mode) THEN
      write(*,*) "We here now"
      map_path = ''
      m_case = 0
      n_case = 0
      n_asp = 0
      stress_mode = ''
      stress_value = 0.0d0
      crack_density = 0.0d0
      early_stop = .false.
      OPEN(newunit=caseUnit, file=trim(inputPath)//"/case.nml", &
           status='old', action='read', iostat=is)
      READ(caseUnit, nml=case, iostat=is)
      CLOSE(caseUnit)
      IF (is /= 0) ERROR STOP "ERROR: cannot read case.nml"
      IF (n_case /= nmax) ERROR STOP "ERROR: case.nml n does not equal configured nmax"
      IF (n_asp <= 0) ERROR STOP "ERROR: case.nml n_asp must be positive"
      IF (m_case <= 0) ERROR STOP "ERROR: case.nml m must be positive"
      IF (trim(stress_mode) /= 'uniform') ERROR STOP "ERROR: stress_mode not implemented"

      INQUIRE(file=trim(map_path), exist=flag, size=mapSize)
      IF (.NOT.flag) ERROR STOP "ERROR: Dc map file does not exist"
      IF (mapSize /= m_case*m_case*8) ERROR STOP "ERROR: Dc map size mismatch"
      ALLOCATE(dc_full(m_case,m_case))
      OPEN(newunit=caseUnit, file=trim(map_path), form='unformatted', &
           access='stream', status='old', action='read', iostat=is)
      IF (is /= 0) ERROR STOP "ERROR: cannot open Dc map"
      READ(caseUnit, iostat=is) dc_full
      IF (is /= 0) ERROR STOP "ERROR: cannot read Dc map"
      CLOSE(caseUnit)

      OPEN(newunit=caseUnit, file=trim(inputPath)//"/asperity_count.txt", &
           status='old', action='read', iostat=is)
      IF (is /= 0) ERROR STOP "ERROR: cannot open asperity_count.txt"
      READ(caseUnit, *, iostat=is) asperityCount
      CLOSE(caseUnit)
      IF (is /= 0 .OR. asperityCount /= n_asp) &
         ERROR STOP "ERROR: asperity count mismatch"
      ALLOCATE(ix_array(asperityCount), iy_array(asperityCount), x0(asperityCount), y0(asperityCount), rinis(asperityCount))
      OPEN(newunit=caseUnit, file=trim(inputPath)//"/asperity_x.bin", &
           form='unformatted', access='stream', status='old', action='read', iostat=is)
      IF (is /= 0) ERROR STOP "ERROR: cannot open asperity_x.bin"
      READ(caseUnit, iostat=is) ix_array
      IF (is /= 0) ERROR STOP "ERROR: cannot read asperity_x.bin"
      CLOSE(caseUnit)
      OPEN(newunit=caseUnit, file=trim(inputPath)//"/asperity_y.bin", &
           form='unformatted', access='stream', status='old', action='read', iostat=is)
      IF (is /= 0) ERROR STOP "ERROR: cannot open asperity_y.bin"
      READ(caseUnit, iostat=is) iy_array
      IF (is /= 0) ERROR STOP "ERROR: cannot read asperity_y.bin"
      CLOSE(caseUnit)
      DO i = 1, asperityCount
         IF (ix_array(i) < 1 .OR. ix_array(i) > m_case .OR. &
             iy_array(i) < 1 .OR. iy_array(i) > m_case) &
             ERROR STOP "ERROR: asperity coordinate outside [1,m]"
         x0(i) = REAL(ix_array(i),8)
         y0(i) = REAL(iy_array(i),8)
      END DO
      CALL read_vector_checked(trim(inputPath)//"/asperity_r.bin", rinis, asperityCount)
      IF (SIZE(x0) /= asperityCount) ERROR STOP "ERROR: asperity_x.bin size mismatch"
      IF (SIZE(y0) /= asperityCount) ERROR STOP "ERROR: asperity_y.bin size mismatch"
      IF (SIZE(rinis) /= asperityCount) ERROR STOP "ERROR: asperity_r.bin size mismatch"
   ELSE
      ALLOCATE(dc_full(256,256))

   ! For testing many hypocenters: load het. map and hypocenter coordinates before loop
   ! to avoid loading the same data multiple times.
   ! Renormalization OFF: instead of generating the asperity map, load it from file
   filenameHetero = trim(inputPath)//"/hetero.bin"
   filenameStress = trim(inputPath)//"/stressField.bin"
   filenameX0 = trim(inputPath)//"/X0.bin"
   filenameY0 = trim(inputPath)//"/Y0.bin"
   filenameRinis = trim(inputPath)//"/Rinis.bin"

   open(unit=19, file=trim(inputPath) // 'asperityCount.txt', status="old", action="read")
   read(19, *) asperityCount
   close(19)
   write(*,*) "Loaded asperity count from file."

   open(unit=19, file=filenameHetero, form="unformatted", access="stream")
   read(19) dc_full
   close(19)
   write(*,*) "Loaded asperity map from file."

   open(unit=19, file=filenameStress, form="unformatted", access="stream")
   read(19) stressField
   close(19)
   write(*,*) "Loaded stress field from file."

   call read_vector_checked(filenameX0, x0, asperityCount)
   write(*,*) "Loaded x0 from file."
   call read_vector_checked(filenameY0, y0, asperityCount)
   write(*,*) "Loaded y0 from file."
   call read_vector_checked(filenameRinis, rinis, asperityCount)
   write(*,*) "Loaded rinis from file."
   END IF

   ns = ixmax/256 ! this probably needs adjusting when I change nmax, nscale, npower.
   if(ns.lt.1) ns = 1

! Calculating Green's function Kernels on fault plane and offplane
   kernelMemoryEstimate = size(zker)*16.0d0*10.0d0**(-9) ! rough estimate of memory used by kernel
   write(*,*) "Calculating Green's function Kernels..."
   write(*,'("Estimated kernel size: ", F8.3, " GB")') kernelMemoryEstimate ! rough estimate of memory used by kernel
   offset = 5.d0 ! z-coordinate of off-plane measurement plane
   call date_and_time(VALUES=kernelStartTime)
   !call get_resp(p000, zker, itmx, ndata1, ndata2, nmax, 0.d0, facbiem, 31) ! get onplane kernel for shear stress
   !call get_resp(p000_offset, zker_offset, itmx, ndata1, ndata2, nmax, offset, facbiem, 31) ! get offplane kernel for shear stress at z = offset

! Writing on-plane Green's function Kernel to file to allow loading it from file instead of recalculating every time
! This can be commented out once the Kernel has been generated and saved.
!open(12, file=savePath2 // 'p000_val.dat')
!write(12, '(5f10.3)') p000
!close(12)

! call write_cmplx_2DArray_bin(zker, savePath2 // 'zker_double.bin')
! write(*,*) 'Made it here :)'

! Loading p000 and the Kernel from their respective files
write(*,*) 'Loading pre-saved kernel from file...'
open(12, file="kernel/" // 'p000_val.dat', status="old")
read(12,*) p000
close(12)

open(unit=19, file="kernel/" // 'zker.bin', form="unformatted", access="stream")
read(19) zker
close(19)

call date_and_time(VALUES=kernelEndTime)

kernelDiffTime = abs(kernelEndTime(5)*3600 + kernelEndTime(6)*60 + kernelEndTime(7) - & ! Will fail at midnight :)
      (kernelStartTime(5)*3600 + kernelStartTime(6)*60 + kernelStartTime(7)))
   write(*,*) 'Kernel time:', kernelDiffTime, 'seconds.'

   name2 = dir(1:ndir)//'/hoge2.dat'
   open(12, file=name2)
   write(12, '(5i10)') nmax, nscale, npower, ixmax, itmx
   write(12, '(5f10.3)') mu, alpha, tp0, tr0, t0
   write(12, '(4f10.3)') dc0, dcmax, r0, rini
   write(12, '(4i10)') ndense, nscale2, npower2, nhypo
   close(12)

   isimMax = asperityCount
   write(*,*) "Number of hypocenters to be tested:", isimMax

   allocate(eventMagnitudes(1:isimMax))
   allocate(runawayChecks(1:isimMax))
   !eventMagnitudes = 0
   !dc_full = transpose(dc_full)
   !write(*,*) "Transposed asperity map."

!!
!! ITERATION OF HYPOCENTER LOCATION
!!
!! isim0 read by a parameter file
   ! Beginning of hypocenter loop and data parallelization region.
   IF (new_mode) THEN
      stressField = 0.0d0
      stressField = stress_value
      tau0 = stress_value
      zvel = (0.0d0,0.0d0)
      zans = (0.0d0,0.0d0)
      zdata = (0.0d0,0.0d0)
      OPEN(newunit=magUnit, file=trim(outputPath)//'eventMagnitudes.txt', &
           status='replace', action='write')
      OPEN(newunit=checkUnit, file=trim(outputPath)//'runawayChecks.txt', &
           status='replace', action='write')
   END IF
   write(*,*) "Starting hypocenter loop, copying to GPU..."
   !$acc data copyin(zker, zvel) copy(zans)
   !do isim = isim0, isim0
   !do isim = 1, isimMax
   do isim = 1, isimMax
      ihypo = isim
      IF (new_mode) THEN
         zvel = (0.0d0,0.0d0)
         zans = (0.0d0,0.0d0)
         zdata = (0.0d0,0.0d0)
         vel = 0.0d0
         vel2 = 0.0d0
         smrate = 0.0d0
         smoment = 0.0d0
         allRuptureTimes = 0.0d0
         allSlips = 0.0d0
         allSlipVelocities = 0.0d0
         allOnplaneStresses = 0.0d0
         allMw = 0.0d0
         !$acc update device(zvel,zans)
      END IF
      write(*,*) "Now testing hypocenter location", ihypo, "out of", isimMax
      write(*,*) "Hypocenter location (x,y):", x0(ihypo), y0(ihypo)
      write(*,*) "Nucleation radius:", rinis(ihypo)
      write(*,*) "Dc value at hypocenter:", dc_full(floor(x0(ihypo)), floor(y0(ihypo)))
      write(*,*) "Stress value at hypocenter:", stressField(floor(x0(ihypo)), floor(y0(ihypo)))
!! test
      !if(isim.eq.0) ihypo = 1
!! two scenarios of Mw3.8 for Aochi & Burnol (2018)
      !if(isim.eq.1) ihypo = 537
      !if(isim.eq.2) ihypo = 546
! for checking large events
      !if(isim.eq.1) ihypo = 806
      !if(isim.eq.2) ihypo = 7987
      !if(isim.eq.3) ihypo = 9141
      !if(isim.eq.4) ihypo = 10426
      !if(isim.eq.5) ihypo = 12746
      !if(isim.eq.6) ihypo = 13375

      ! Renormalization ON: generate asperity map from scratch and then renormalize it with renormalize_dcmap
      !r_asperity = 100
      !call make_homogeneous_DCmap(dcorg, x0, y0, ixmax, dc0, dcmax, r_asperity, ihypo)
      ! call make_fractal_DCmap(dcorg, x0, y0, nscale, npower, ndense, ixmax, dc0, r0)
      ! write(*,*) "Hypocenter location (x,y):", x0(ihypo), y0(ihypo)

      ! For testing (multiple) events on large het. map: loading het. map and hypocenter coordinates
      ! inside the loop, so different sections of the het. map can be accessed.
      ! Renormalization OFF: instead of generating the asperity map, load it from file
      ! open(unit=19, file=savePath2 // 'full_hetero.bin', form="unformatted", access="stream")
      ! read(19) dc_full
      ! close(19)
      ! write(*,*) "Loaded asperity map from file."

      ! open(unit=19, file=savePath2 // 'full_x0.bin', form="unformatted", access="stream")
      ! read(19) x0
      ! close(19)
      ! write(*,*) "Loaded x0 from file."

      ! open(unit=19, file=savePath2 // 'full_y0.bin', form="unformatted", access="stream")
      ! read(19) y0
      ! close(19)
      ! write(*,*) "Loaded y0 from file."

      ! Renormalization OFF: cut appropriate part from the full heterogeneity map depending on hypocenter location and dimensions of the non-renormalization domain.
      ! Not necessary when testing the pre-prepared small het. maps!
      !call cut_from_full_Dc(dc_full, dcorg, x0(ihypo), y0(ihypo), ixmax, ixmax)

      ! When testing small het. maps, simply use the section cut from the full map that was loaded before the loop:
      IF (new_mode) THEN
         ix32 = INT(x0(ihypo))
         iy32 = INT(y0(ihypo))
         rini = rinis(ihypo)
         xhypo = REAL(nmax/2+1,8)
         yhypo = REAL(nmax/2+1,8)
         call cut_from_full_Dc_periodic(dc_full, dcorg, ix32, iy32, nmax, nmax)
      ELSE
         dcorg = dc_full
      END IF

      ! write(num, '(i5.5)') ihypo
      ! name6 = dir(1:ndir)//'/output'//num(1:5)//'i.dat'
      ! open(16, file=name6)
      ! write(16, '(i10, 2f10.3)') ihypo, x0(ihypo), y0(ihypo)
      ! write(16, '(f10.3)') rini
      ! close(16)

!!
!! ITERATION OF STAGE
!!    
      STAGE: do iter = 0, npower ! loop over different scales
         kmax = itmx
         ns = nscale**iter ! scale factor determines how many original grid cells are aggregated into one cell. nscale = 4 by default
         allRuptureTimes = 0.0d0 ! fill rupture time array with 0s
         nmax2 = nmax*nscale**iter ! For renormalization. nmax: number of grid cells in coarse grid, nmax2: "physical" size of region that coarse grid spans, in elementary grid cells

! RENORMALIZATION
         ! Renormalization ON: call renormalization subroutine to get renormalized heterogeneity map for current scale stage.
         !call renormalize_dcmap(dc, dcorg, x0, y0, ihypo, nmax, nmax2, ixmax, ns) ! call subroutine for renormalization of the heterogeneity map.
         ! Renormalization OFF: no renormalization needed.
         dc = dcorg ! skip renormalization, simply use section cut from full map.

         name7 = dir(1:ndir)//'/dc.dat'
         !call write_real_2DArray_bin(dc, name7)
         call write_real_2DArray(dc, name7)

! INITIALIZATION OF PARAMETERS
         vel = 0.0d0 ! vel(i,j,k): slip velocity at every coarse grid-cell and time set to 0
         smrate = 0.0d0 ! smrate(k): moment release rate at every time set to 0

         call homogeneous_friction(w, tau0, tp, tr, dc, sigma, a, iv, irup, &
            t0, tp0, tr0, ns, ds, rad, nmax, iter, x0(ihypo), y0(ihypo), rinis(ihypo)) ! Hypocenters in center of domain: xhypo, yhypo; Hypocenters moving around: x0(ihypo), y0(ihypo)

         tau0 = stressField ! set background stress to pre-loaded heterogeneous stress field

         if( iter.ne.0 ) then ! after first scale stage:
            kmax = itmx
            if( iter.eq.npower) kmax = itmx
            kmin = itmx1/nscale ! this has to do with continuing the calculation at a certain time step after changing scales, I think

            do k = 1, nscale*(itmx1/nscale) ! maybe transfer results from previous finer scale to coarser scale? ask Hideo
               n = (k-1)/nscale + 1
               do i = 1, nmax
                  l = (i-1)/nscale + 1 + (nscale-1)*nmax/(2*nscale) ! mapping from (i,j,k) indices to (l,m,n) indices
                  do j = 1, nmax
                     m = (j-1)/nscale + 1 + (nscale-1)*nmax/(2*nscale)
                     if( vel2(i,j,k).ne.0. )then
                        vel(l,m,n) = vel(l,m,n) + &
                           vel2(i,j,k)/(nscale*nscale*nscale) ! transfer slip velocities temporarily saved in vel2 (see below) to new indices
                     endif
                  enddo
               enddo
            enddo
         endif

         icheck = 0 ! later used to check if rupture reached domain boundaries
         icheck3 = 0 ! later used for fractional domain boundary rupture check
         nbound_reached = 0 ! later ued for fractional domain boundary rupture check
         itmx1 = kmax ! effective time limit for current iteration stage
         smoment = 0.0d0 ! seismic moment will be accumulated in smoment(k)

         ! Setting book-keeping arrays for python output to 0 at the beginning of each stage
         allRuptureTimes = 0 ! store rupture times in book keeping array
         allSlips = 0
         allSlipVelocities = 0
         allOnplaneStresses = 0
         allMw = 0

! ITERATION OF TIME
         TIME: do k = 1, kmax ! this is the main time loop, central piece of this code!!!
            if( mod(k, 20).eq.0 ) write(6,'(a20, 3i5)') "SIMULATION", ihypo, iter, k ! write hypocenter location, scale stage, and time step to terminal
            write(timeStepString, '(G0)') k
            if( mod(k, 20).eq.0 ) call print_mem("Memory usage at time step " // trim(timeStepString)) ! print memory usage to terminal every 20 time steps
            icheck2 = 0 ! tracks if any cell is slipping at current time-step

            if ( k.ne.1 ) then ! if the first time step has passed...
               do idata=1, ndata1*ndata2 ! ... prepare to compute convolution with velocity history via FFT
                  zdata(idata) = cmplx(0.0d0, 0.0d0) ! velocity history will be stored here
               enddo
               do j = 1, nmax
                  do i = 1, nmax
                     idata = i + (j-1)*ndata1 ! transform (i,j) to single index for 1D vector
                     zdata(idata) = cmplx(dble(vel(i,j,k-1)), 0.0d0) ! fill zdata with slip velocities from previous time step
                  enddo
               enddo
               call fourn(zdata, ndata, 2, 1) ! now, run FFT with slip velo history
               do idata=1, ndata1*ndata2
                  zvel(idata, k-1) = cmplx(zdata(idata), kind=4) ! zvel contains FFT results for all time steps
               enddo

               !ssPush updated column in zvel to GPU
               !$acc update device(zvel(:, k-1))

               ! GPU parallel section
               !$acc parallel loop gang vector private(n)
               do idata=1, ndata1*ndata2
                  zans(idata) = (0.0d0, 0.0d0) ! set zans to 0
                  !zans_offset(idata) = (0.0d0, 0.0d0) ! do the same for zans_offset

                  !$acc loop seq
                  do n=1, k-1 ! this is the actual convolution, carried out over all previous time steps -> over the full slip velo history
                     zans(idata) = zans(idata) +  &
                        zker(idata, k-n)*zvel(idata, n) ! multiply kernel with slip velo histories in frequency domain and sum up -> convolution in space domain

                     !zans_offset(idata) = zans_offset(idata) + &
                     !   zker_offset(idata, k-n)*zvel(idata, n) ! do the same for offplane kernel
                  enddo
               enddo
               !$acc end parallel loop

               ! Bring zans back to CPU
               !$acc update self(zans)

               call fourn(zans, ndata, 2, -1) ! FFT backtransform on CPU to obtain stress change caused by past slip action
               !call fourn(zans_offset, ndata, 2, -1) ! same thing for offplane stress
            endif

            ! double spatial loop on CPU updating zvel etc
            do i=1, nmax
               do j=1, nmax
                  idata = i + (j-1)*ndata1 ! map (i,j) to 1D vector array again

                  if( k.ne.1 ) then ! again for all time steps other than the first...
                     ans = facfft*dble(zans(idata)) ! get the result of the FFT backtransform by multiplying with a normalization factor.
                     !ans_offset = facfft*dble(zans_offset(idata)) ! and the same for offplane stress
                     dtau = tau0(i,j) + const*ans ! now obtain driving shear stress on cell at (i,j) at time step k by adding the elastic stress perturbation to the background stress
                     !dtau_offset(i,j) = tau1(i,j) + const*ans_offset
                  else ! remember: const = sqrt(3.0d0)/(4.0d0*pi)*mu is a factor to get the stress units right
                     dtau = tau0(i,j) ! in first time step, dtau is simply the background stress
                     !dtau_offset = tau0(i,j)
                  endif
                  dsigma = sigma(i,j) ! current shear strength at cell (i,j), to be compared with dtau
                  ! sigma is initialized as yield stress and then updated according to slip weakening law below

                  if( iter.ne.0.and.k.le.kmin ) then ! special case exception for non-zero stage iterations
                     if( vel(i,j,k).ne.0. ) then ! if velo at (i,j,k) is not 0...
                        iv(i,j) = 1 ! assign the cell as "slipping"
                     else
                        iv(i,j) = 0 ! else, assign it as "locked", except if dtau (driving stress) exceeds dsigma (shear strength)
                        if( dtau.gt.dsigma ) iv(i,j) = 2 ! in that case: mark as failed/nucleated
                     endif
                  else
                     if( iv(i,j).eq.0 ) then ! this is the main velocity update, core of the code! if cell is assigned as locked...
                        vel(i,j,k) = 0.0d0 ! ... set its slip velo to 0.
                        if( dtau.gt.dsigma ) then
                           iv(i,j) = 2 ! but if driving stress exceeds strength, set it as failing
                           !write(*,*) "nucleation at ", i, j, k, dtau, dsigma
                        endif
                     else
                        iv(i,j) = 1 ! assign cell as slipping if it was either 1 or 2 in the previous time step.
                        if( dc(i,j).eq.0.0d0.or.(const*p000 + a(i,j)*dt).ge.0. ) then ! if this criterion holds (ask Hideo. Cell reached residual strength?),
                           ! for Dc =  0, a(,j) = inf, so this always holds!
                           vel(i,j,k) = (tr(i,j) - dtau)/(const*p000) ! assign slip velocity according to velo = (residual stress - driving stress)/unit factor (?)
                        else ! if the criterion does not hold, assign velo according to slightly altered law
                           vel(i,j,k)  = (dsigma - dtau)/(const*p000 + a(i,j)*dt) ! what does the term a(i,j)*dt mean physically? Ask Hideo.
                           if((w(i,j)+vel(i,j,k)*dt).gt.dc(i,j)) then ! if accumulated slip at position larger than critical slip distance...
                              vel(i,j,k) = (tr(i,j) - dtau)/(const*p000) ! slip velo is residual stress - driving stress / unit factor
                           endif
                        endif
                        if(vel(i,j,k).lt.0.) then ! if slip velo becomes negative, set it to 0 and assign the cell as locked
                           vel(i,j,k)  = 0.0d0
                           iv(i, j) = 0
                           if( dtau.gt.dsigma ) iv(i,j) = 2 ! ..., but if dtau > dsigma reassign it as failing
                        endif
                     endif
                  endif
                  ! now, update stress, slip, etc
                  stress(i,j) = dtau + const*p000*vel(i,j,k) ! instantaneous stress? Ask Hideo. This line puzzles me; why multiply again with scaled velo?
                  !if ((stress(32,32).eq.0.0d0).and.i.eq.32.and.j.eq.32) then
                  !    write(*,*) "neg. stress at origin", k, dtau, vel(i,j,k), const*p000*vel(i,j,k), stress(32,32)
                  !end if
                  ! if (dtau.lt.0.0d0) write(*,*) "negative dtau ", i, j, k, dtau
                  tau(i,j) = dtau ! store driving stress for later use
                  w(i,j) = w(i,j) + vel(i,j,k)*dt ! Euler time integration of slip to obtain w at cell
                  !if (vel(i,j,k)*dt.lt.0.0d0) then
                  !   write(*,*) "negative slip ", i, j, k, vel(i,j,k), dt, w(i,j)
                  !end if
                  if( iter.ne.npower ) vel2(i,j,k) = vel(i,j,k) ! if the final scale stage has not been reached, store velocity field in vel2
                  if( w(i,j).ge.dc(i,j) ) then ! if accumulated slip exceeds fracture energy... (changed from gt to ge on 23rd Nov 2026)
                     sigma(i,j) = tr(i,j) ! ..., sigma becomes residual stress
                     !write(*,*) "So umm this happened"
                  else
                     sigma(i,j) = tp(i,j) - a(i,j)*w(i,j) ! if not, it is updated according to the linear slip weakening with slide from tp to tr with slope a.
                     !write(*,*) "So yeah that just happenend", w(i,j), dc(i,j)
                  endif
                  if( irup(i,j).lt.0.and.vel(i,j,k).ne.0.) irup(i,j) = k ! track which cells have been reached by rupture and assign rupture time(index)

                  if((i.eq.1.or.i.eq.nmax).and.vel(i,j,k).ne.0.) then 
                          icheck = 1 ! if cell at edge of scale stage is reached by rupture, set icheck to 1
                          nbound_reached = nbound_reached + 1
                  endif

                  if((j.eq.1.or.j.eq.nmax).and.vel(i,j,k).ne.0.) then
                          icheck = 1 ! if cell at edge of scale stage is reached by rupture, set icheck to 1
                          nbound_reached = nbound_reached + 1
                  endif

                  if( vel(i,j,k).ne.0.) icheck2 = 1 ! if there is a rupture at all, set icheck2 to 1 (if icheck2 = 0, rupture has died out)

                  smrate(k) = smrate(k) + vel(i,j,k)*alpha ! update moment release rate by summing up slip velos from all cells, scaled by alpha (ask Hideo)
                  smoment(k) = smoment(k) + w(i,j)*ns ! update total released moment with time integrated slip, scaled by ns
               enddo
            enddo

            if(real(nbound_reached) >= boundary_threshold*real(nmax*nmax)) then
                    icheck3 = 1
            endif

            allRuptureTimes(:,:,k) = irup ! store rupture times in book keeping array
            allSlips(:,:,k) = w
            allSlipVelocities(:,:,k) = vel(:,:,k)*alpha ! should be dtau_offset, set 0 for the moment as offplane stress calculation is disabled
            allOnplaneStresses(:,:,k)  = stress
            if(k.eq.1) then
                    startEndFieldData1(:,:,1) = stress
                    startEndFieldData2(:,:,1) = irup
                    startEndFieldData3(:,:,1) = w
                    startEndFieldData4(:,:,1) = vel(:,:,k)*alpha
            endif
            !write(*,*) "Stress at selected element: ", k, stress(50, 32), dtau, dsigma
            !write(*,*) "Data saved for time step ", k

         !   if( iter.le.npower ) then ! if final scale stage has not been reached, write output files every time step (took this out)
      	!       write(num, '(i5.5)') ihypo
         !     write(num2,'(i4.4)') iter*1000 + k
         !     name3 = dir(1:ndir)//'/'//num(1:5)//'_step'//num2(1:4)//'.dat'
         !     open(13, file=name3)

         !     do i = 1, nmax
         !       do j = 1, nmax
         !         write(13, '(f7.1, 1x, f7.1, 1x, 3f13.8)') &
         !  		real(i), real(j), vel(i,j,k)*alpha, w(i,j)*ns, stress(i,j)
         !       enddo
         !     enddo
         !     close(13)
         !   endif

            !if( k.eq.itmx.or.(iter.ne.npower.and.icheck.eq.1).or.icheck2.eq.0) then ! if maximum iterations are reached, or rupture has reached boundary of current scale, or rupture has died out...
            !if( k.eq.itmx.or.icheck2.eq.0) then ! Altered end criterion: only stop if max time steps reached or rupture died, allow rupture to reach boundary.
            !if( k.eq.itmx.or.icheck.eq.1.or.icheck2.eq.0) then ! End criterion (***): stopping when rupture reaches boundary at first stage
            if(k.eq.itmx.or.icheck2.eq.0.or.icheck3.eq.1) then ! End criterion (IV): stopping when rupture affects 10% of boundary
               ! write stage results to output files.

               ! Fill book-keeping array with final state of field data
               startEndFieldData1(:,:,2) = stress
               startEndFieldData2(:,:,2) = irup
               startEndFieldData3(:,:,2) = w
               startEndFieldData4(:,:,2) = vel(:,:,k)*alpha
               
               ! Convert to physical outputs
               coef = (0.4)**3*(ds*ns)**2*mu*10.0**9
               dsreal = 4.d0*ns*ds
               dtreal = dsreal/(2.*alpha*1000.)

               ! get file tags ready
               write(num,'(i5.5)') ihypo
               write(num2,'(i1.1)') iter
               write(isimString, '(G0)') isim

               !!! Writing new book-keeping files for python here !!!
               name99  = 'ruptureTimes'//num2(1:1)// '_' // trim(isimString) // '.bin'
               name98  = 'slipHistories'//num2(1:1)// '_' // trim(isimString) // '.bin'
               name97  = 'offPlaneStress'//num2(1:1)// '_' // trim(isimString) // '.bin'
               name96  = 'heterogeneity'//num2(1:1)// '_' // trim(isimString) // '.bin'
               name94  = 'onPlaneStress'//num2(1:1)// '_' // trim(isimString) // '.bin'
               name100 = 'slipVelocities'//num2(1:1)// '_' // trim(isimString) // '.bin'
               call write_real_3DArray_bin(allRuptureTimes, trim(outputPath)//name99)
               call write_real_3DArray_bin(allSlips, trim(outputPath)//name98)
               call write_real_3DArray_bin(allOnplaneStresses, trim(outputPath)//name94)
               call write_real_3DArray_bin(allSlipVelocities, trim(outputPath)//name100)
               !call write_real_2DArray_bin(dc*ns, savePath1//name96)

               !call write_real_3DArray_bin(startEndFieldData1, trim(outputPath)//name94) !save stress
               !call write_real_3DArray_bin(startEndFieldData2, trim(outputPath)//name99) !save rupture times
               !call write_real_3DArray_bin(startEndFieldData3, trim(outputPath)//name98) !save slip histories
               !call write_real_3DArray_bin(startEndFieldData4, trim(outputPath)//name100) !save slip velocities
               !call write_real_3DArray_bin(vel*alpha, savePath1//name100) ! multiply slip velos with alpha to get proper units

               !name3 = 'moment'//num2(1:1)//'.dat'
               !call write_real_1DArray(smoment*(4.0d0/1000.0d0)*dsreal**2*mu*10.0**9, &
               ! savePath1//name3, '(i5, 1x, ES25.16)')

               !call write_real_1DArray(smrate*dtreal*dsreal**2*mu*10.0**9, &
               ! savePath1//'momentRate'//num2(1:1)//'.dat', '(i5, 1x, ES25.16)')

               smo = 0.0d0
               do i = 2, k
                  smo = smo + smrate(i-1)*dtreal*dsreal**2*mu*10.0**9
                  mw =  (log10(smo)-9.1)/1.5
                  allMw(i) = mw ! store magnitude history in array for later output
               enddo
               !call write_real_1DArray(allMw, savePath1//'magnitude'//num2(1:1)//'.dat', '(i5, 1x, ES25.16)')

               ! Prepare filenames
               filenameMoment = trim(outputPath) // 'moment_' // trim(isimString) // '.bin'
               filenameMomentrate = trim(outputPath) // 'momentRate_' // trim(isimString) // '.bin'
               filenameMagnitude = trim(outputPath) // 'magnitude_' // trim(isimString) // '.bin'

               !call write_real_1DArray_bin(smoment, filenameMoment)
               !call write_real_1DArray_bin(smrate, filenameMomentrate)
               !call write_real_1DArray_bin(allMw, filenameMagnitude)

               call write_real_1DArray_bin(smoment*coef, filenameMoment)
               call write_real_1DArray_bin(smrate*dsreal**2*mu*10.0**9, filenameMomentrate)
               call write_real_1DArray_bin((log10(smoment*coef)-9.1)/1.5, filenameMagnitude)

               eventMagnitudes(ihypo) = allMw(k)
               write(*,*) "Event magnitude: ", eventMagnitudes(ihypo)

               runawayChecks(ihypo) = icheck3
               write(*,*) "Classified as runaway rupture: ", runawayChecks(ihypo)
               IF (new_mode) THEN
                  WRITE(magUnit, '(ES16.8)') eventMagnitudes(ihypo)
                  WRITE(checkUnit, '(I1)') int(runawayChecks(ihypo))
                  FLUSH(magUnit)
                  FLUSH(checkUnit)
               END IF

!                name3 = dir(1:ndir)//'/output'//num(1:5)//num2(1:1)//'.dat'
!                open(13, file=name3)

!                smo = 0.0d0
!                do i = 1, nmax
!                   do j = 1, nmax
!                      write(13, 105) i, j, dc(i,j)*ns, irup(i,j), w(i,j)*ns, dtau_offset(i,j)
!                      if(w(i,j).ne.0.) smo = smo + w(i,j)*ns
! 105                  format(2i5, 1x, f9.3, i10, 1x, f9.3, 1x, f9.3)
!                   enddo
!                enddo
!                close(13)

!                smo = 4.*(smo/1000.)*dsreal**2*mu*10.0**9
!                mw = (log10(smo)-9.1)/1.5 ! calculate the magnitude of the event
!                name4 = dir(1:ndir)//'/output'//num(1:5)//'f.dat'
!                open(14, file=name4)
!                write(14, '(3i5)') ihypo, iter, k
!                write(14, '(e10.4, 2f10.3, f10.4)') smo, mw, dsreal, dtreal
!                do it=1, k
!                   write(14, '(i5,f12.4,2e12.4)') it, it*dtreal, smoment(it)*coef, &
!                      (smoment(it)-smoment(it-1))*coef/dtreal
!                enddo
!                close(14)

!                name5 = dir(1:ndir)//'/moment'//num(1:5)//num2(1:1)//'.dat'
!                open(15, file=name5)
!                smo = 0.0d0
!                do k1 = 1, k
!                   smo = smo + smrate(k1)*dtreal*dsreal**2*mu*10.0**9
!                   mw =  (log10(smo)-9.1)/1.5
!                   write(15, '(f15.6, e15.5, e15.5, f15.5)') &
!                      k1*dtreal, smrate(k1)*dsreal**2*mu*10.0**9, smo, mw
!                enddo
!                close(15)

            endif

            if(iter.ne.npower.and.icheck.eq.1) then ! move to next stage if appropriate
               itmx1 = k - 1
               write(6,*) "returning at ...", itmx1
               exit TIME
            endif

            if(icheck2.eq.0) then
               write(6,*) "rupture terminated", iter, k
               exit STAGE
            endif

            if(k.eq.itmx) then
               write(6,*) "max. iteration reached", iter, k
               exit STAGE
            endif

            !if(icheck.eq.1) then ! Use this in compund with end criterion (***)
            !   write(6,*) "rupture reached boundary", iter, k
            !   exit STAGE ! Altered end criterion: stopping when rupture reaches boundary of first stage
            !endif

            if(icheck3.eq.1) then ! Use this in compound with end criterion (IV)
                    write(6,*) "10% of boundary ruptured!", iter, k ! Stopping when rupture breaks 10% of domain boundary
              exit STAGE
           endif

         enddo TIME
         ! end of time loop.
      enddo STAGE
   enddo
   ! End of hypocenter loop and parallelization data region.
   !$acc end data
   IF (new_mode) THEN
      CLOSE(magUnit)
      CLOSE(checkUnit)
      IF (crack_density /= crack_density) ERROR STOP "ERROR: invalid crack_density"
      DEALLOCATE(dc_full)
      GOTO 99
   END IF

   filenameAllMagnitudes = trim(outputPath) // 'eventMagnitudes' // '.txt'
   open(newunit=unit_out, file=filenameAllMagnitudes, status='replace', action='write')
        write(unit_out, '(ES23.15)') eventMagnitudes
   close(unit_out)

   filenameAllRunaways = trim(outputPath) // 'runawayRuptures' // '.txt'
   open(newunit=unit_out, file=filenameAllRunaways, status='replace', action='write')
        write(unit_out, '(ES23.15)') runawayChecks
   close(unit_out)


99 continue
   write(*,*) "END OF SIMULATION"

   call date_and_time(VALUES=endTime)
   write(*,*) 'Ending at', endTime(5), ':', endTime(6), ':', endTime(7)
   diffTime = abs(endTime(5)*3600 + endTime(6)*60 + endTime(7) - & ! Don't run this at midnight :)
      (startTime(5)*3600 + startTime(6)*60 + startTime(7)))
   write(*,*) 'Total time:', diffTime, 'seconds.'

   name95 = 'params4python.dat'
   open(22, file=trim(outputPath)//name95, status='replace', action='write', iostat=is)
   if (is /= 0) error stop "ERROR: cannot create params4python.dat in output directory"
   write(22, '(1i5)')  nmax
   write(22, '(1i5)')  nmax
   write(22, '(1i5)')  itmx+1
   write(22, '(f9.3)') offset
   write(22, '(1i5)') diffTime
   write(22, '(1i5)') kernelDiffTime
   close(22)

contains

   subroutine read_vector_checked(fname, vec, vecsize)
      character(len=*), intent(in) :: fname
      integer, intent(in) :: vecsize
      real(8), allocatable, intent(out) :: vec(:)
      integer :: u
      integer(8) :: fsize

      inquire(file=trim(fname), size=fsize)
      if (fsize /= int(vecsize, 8) * 8_8) then
         print *, "ERROR: size mismatch in ", trim(fname)
         print *, "dims.txt says ", vecsize, " elements (", int(n,8)*8_8, " bytes)"
         print *, "but file actually has ", fsize, " bytes"
         stop 1
      end if

      allocate(vec(vecsize))
      open(newunit=u, file=trim(fname), form='unformatted', &
            access='stream', status='old')
      read(u) vec
      close(u)
   end subroutine read_vector_checked

END

