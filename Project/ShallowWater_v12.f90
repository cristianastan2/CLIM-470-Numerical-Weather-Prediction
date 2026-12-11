!
! this program creates the grid for the bottom topography for
! CLIM470 Project.  The Plus version adds more model features,
! including initial values and 2 timesteps for u, v and h.
! Note that the ridge has not been included
!
! the overall grid is Lx = 6000km, and Ly = 2000km
! grid resolutions (for different simulation runs) are 500, 250 and 125km
!
! in the center is a ridge.  It starts at x = 2500km,
! has a 2km peak at x = 3000km and the other edge is at 3500km.

! the software will create a grid with each cell populated by Hs value
! number of grid cells created is a function of resolution
!
program ShallowWater_v11

    ! integer, parameter  :: nlon=144, nlat=72, ntime=20
    integer, parameter :: i_Lx = 6000, i_Ly = 2000   ! grid size in km
    ! integer, parameter :: i_resolution = 125        ! grid resolution
            ! alternatives are 500, 250, 125
    integer :: i_nlon, i_nlat       ! (i_Lx/i_resolution)+1
    ! integer, parameter :: i_nlat = (i_Ly/i_resolution)+1
    integer :: allocation_status
    integer, parameter :: i_mtnstart = 2500, i_mtnend = 3500 ! ridge parms

    integer, parameter :: i_numvars = 1    ! number variables in output
            ! will only do surface height Hs initially
    real :: r_Hs = 0
    integer :: i_i, i_outer      ! for do loop

    integer, dimension(3) :: a_resolution, a_timestep_sec
    integer :: i_recl, i_recl_steps      ! record length for write
    ! idata is an array for the bottom surface topography
    ! n_zero, n_one, n_two, and n_steps are arrays for timesteps
    real, dimension(:, :, :), allocatable :: idata    ! bottom surface topo
    real, dimension(:, :, :), allocatable :: n_zero, n_one, n_two, n_steps
    real :: r_uwind, r_vwind, r_h, r_f      ! variables used by model
    real :: r_utend, r_vtend, r_htend    ! diagnostic variables for time steps
    integer :: i_deltat, i_stepnum, i_max_steps          ! values for time steps
    integer :: write_counter = 0

    real :: r_vorticity = 5     ! dummy value for testing
    real :: r_kenergy = 8       ! dummy value for testing

    !    mel - variable for u_tend
    real :: dx, dy
    real, parameter :: grav = 9.81

    integer :: col_u = 1        ! u value (fortran is 1-based for array columns)
    integer :: col_v = 2        ! v value
    integer :: col_h = 3        ! height of water column above surface
    integer :: col_utend = 4   ! tendency for this u
    integer :: col_vtend = 5    ! tendency for v
    integer :: col_htend = 6   ! not used, but might be useful for geopotential height
                ! note that not all 6 columns need to be written
                ! columns to be written are selected during the write process
    logical :: b_runsteps = .true.      ! controls whether steps files are wrtten

    character(len=50) :: outfile    ! used for file name in open statements
    character(len=50) :: csv_file_name    ! file name for CSV file


    character(len=8)   :: date_str   ! will hold yyyymmdd
    character(len=10)  :: time_str   ! will hold hhmmss.sss
    character(len=100) :: filename
    character(len=2) :: software_version = 'V12'

    ! *****  end of variable definitions

    ! ******  variable initialization follows
    a_resolution(1:3) =  (/ 0, 0, 0 /)
    a_timestep_sec(1:3) = (/ 0 , 0, 0/)  ! from Arakawa
    !   changed 250 from 5*60 to test.  changing 125 from 25*60 also
    i_max_steps = 5000

    call get_parameters(a_resolution(1), a_timestep_sec(1), i_max_steps)

    print*, "input parms (res, step, max): ",   &
            a_resolution(1), a_timestep_sec(1), i_max_steps

    !****
    ! this outerloop wraps around the inner steps.  it uses a do loop
    ! to determine which resolutions to process
    ! PART 1 produces the initial topo, creating
    ! the idata array for later use in the timesteps.  Idata is also
    ! written out to a file for debugging and plotting
    ! PART 2 builds arrays for timesteps 1, 2 3
    !********
    outerdo: do i_outer = 1, 1 ! outer loop... one loop per resolution
        i_nlon = (i_Lx/a_resolution(i_outer))+1
        i_nlat = (i_Ly/a_resolution(i_outer))+1
        ! Note that arrays are for cell edges, not centers, hence +1
        allocate (idata(i_nlon, i_nlat, 1), stat = allocation_status)
        allocate (n_zero(i_nlon, i_nlat, 6))   ! 6 values associated with each lon, lat
        allocate (n_one(i_nlon, i_nlat, 6))
        allocate (n_two(i_nlon, i_nlat, 6))
        allocate (n_steps(i_nlon, i_nlat, 6))    ! for step 3 and beyond
        print*, " status of idata allocation: ", allocation_status
        i_recl = i_nlon*i_nlat*4
        i_deltat = a_timestep_sec(i_outer)

        print*, "**********************"
        print*, "running outer loop: ", i_outer
        print*, "timestep, max, and resolution: ", i_deltat, i_max_steps, a_resolution(i_outer)
        print*

        ! mel grid spacing for u_tend
        dx = real(a_resolution(i_outer))*1000.0
        dy = dx

        ! Ask only for the date and time strings.
        ! The names date= and time= tell Fortran which optional argument is which.
        call date_and_time(date=date_str, time=time_str)
        ! date_str = yyyymmdd  -> characters 5-8 are mmdd
        ! time_str = hhmmss.sss -> characters 1-4 are hhmm

        ! *** now set up for writing to the output
        ! outfile="./Hs" + a_resolution(i_outer) + ".dat"
        ! it's BEST to follow this convention so the plotting program can find
        ! your file....
        write(filename, '(A, I0, 7A)') &
                './MK_Hs_', a_resolution(i_outer), '_', software_version, '_', &
                date_str(5:8), '_', time_str(1:4), '.dat'
        open(10,file=filename,form='unformatted',action='write', &
                access='direct',recl=i_recl)
        print*, "filename for idata topodata: ", filename, i_recld

        ! Build the file name. Including the resolution keeps the three runs from overwriting each other.
        write(csv_file_name, '(A, I0, 5A)') './model_diag_', a_resolution(i_outer),  &
                '_', date_str(5:8), '_', time_str(1:4), '.csv'

        ! status='replace' = create the file, or wipe it if it already exists
        ! action='write'   = we will only write to it
        open(unit=14, file=trim(csv_file_name), status='replace', action='write')

        ! Header line: '(A)' writes the text exactly as given
        write(14, '(A)') 'stepnum,elapsed_sec,vorticity,kenergy'    ! header row
        ! recl is record length.  intel fortran has recl unit = 4-byte words
        ! for gfortran it is bytes....
        ! so i_nlon*inlat is right for intel.  i_nlon*i_nlat*4 for gfortran

        ! *************  end of initialization
        !
        ! **** PART 1 - CALCULATE TOPO  ***
        !
        !    now populate the array with problems values, and write out data file
        dotopo: do i_i = 1, i_nlon
            print*, "processing for resolution: ", a_resolution(i_outer)
            ! print*, "currently i_i: ", i_i, " and i_nlon", i_nlon
            r_Hs = 0.0
            i_temp = (i_i - 1) * a_resolution(i_outer)
            ! print*,"i_temp after init for this do (i_i): ", i_i, i_temp
            if ((i_temp <= i_mtnstart).or.(i_temp >= i_mtnend)) then
                    idata(i_i, :, 1) = r_Hs
            else
                CALL calc_Hs(i_temp, a_resolution(i_outer), i_mtnstart, i_mtnend, r_Hs)
                !print*, "longitude and Mountain height: ", i_temp, r_Hs
                idata(i_i, :, 1) = r_Hs
            end if
            ! print*, "i_temp (0-6000), r_Hs: ", i_temp, r_Hs
        end do dotopo

        n = 1
        ! the topo data is one real value per grid cell.  All are written
        ! at once.  The record lenght is set in the OPEN statement above (i_recl)
        ! each value is a single precision real number (4 bytes).
        write(10,rec=n)idata(:,:,1)
        print*, "output file ", filename, "written"
        close(10)
        ! deallocate (idata)   ! need to keep idata for remaining calcs

        ! ********* PART2 -----------------------------------------------------
        ! calculate initial values and create arrays for timesteps 0, 1 and 2
        ! timestep 0 array is populated with initial values
        ! timestep 1 and 2 arrays are calculate with Euler function
        !
        ! now setup initial values, from arakawa paper
        ! initialize model arrays
        n_zero = 0.0
        n_one = 0.0
        n_two = 0.0
        r_uwind = 20.0
        r_vwind = 0.0
        r_h = 5000.0            ! top surface of the fluid

        r_f = 0.0000937        ! this Coriolis f is for lat 40N.  later we will add variable lat
        ! now calculate tendency values for first time-step
        i_stepnum = 0

        ! THE REMAINDER OF THE CODE FOR THIS STEP IS TO BE PROVIDED BY TEAM MEMBERS

        ! Following section added by Nathan 11/14/26
        ! Section for populating timestep 0 initial conditions (u, v, and h)
        n_zero(:, :, :) = 0.0
        do i_j = 1, i_nlat
            do i_i = 1, i_nlon
                ! Surface height (fluid column depth above bottom topography):
                ! h(x, y, t=0) = H0 -  Hs(x, y) for a flat initial surface
                ! note that col_h is depth of water column
                n_zero(i_i, i_j, col_h) = r_h - idata(i_i, i_j, 1)
            end do
        end do
        ! End of section added by Nathan 11/14/26

        ! zonal (u-direction), by Mel (however, may be extra since Nathan initialized)
        ! maybe delete first n_zero and then keep verify init zonal
        ! Using Arakawa and Lamb, init zonal uniform at 20 m/s
        ! Store initial u values at timestep 0

        n_zero(:,:,col_u) = r_uwind

        ! GMG - adding initial values for v and h to facilitate testing...
        n_zero(:,:,col_v) = r_vwind
        ! n_zero(:,:,col_h) = r_h  -----set above by Nathan's code now

        ! verify init zonal
        print*, "Initial zonal wind (m/s): ", n_zero(1,1,col_u)

        ! end zonal wind init mel

        ! mel calculate initial u_tend
        ! du/dt = q*vstar - d(K + Phi)/dx
        call calculate_u_tendency( &
            n_zero(:,:,col_u), &
            n_zero(:,:,col_v), &
            n_zero(:,:,col_h), &
            idata(:,:,1), &
            r_f, grav, dx, dy, &
            n_zero(:,:,col_utend))

        print *
        print *, "DEBUG INFO FOR STEP 1 (N_ZERO)"

        ! check max zonal trend
        ! mel - initial u tendency diagnostics
        print *, "Max absolute u tendency: ", &
            maxval(abs(n_zero(:,:,col_utend)))

        print *, "Location of max absolute u tendency: ", &
            maxloc(abs(n_zero(:,:,col_utend)))

        print *, "U tendency range: ", &
            minval(n_zero(:,:,col_utend)), &
            maxval(n_zero(:,:,col_utend))

        ! initialize field diagnostics
        print *, "Height range: ", &
            minval(n_zero(:,:,col_h)), &
            maxval(n_zero(:,:,col_h))

        print *, "Topo range: ", &
            minval(idata(:,:,1)), &
            maxval(idata(:,:,1))

        print *, "Surface elevation range: ", &
            minval(n_zero(:,:,col_h)+idata(:,:,1)), &
            maxval(n_zero(:,:,col_h)+idata(:,:,1))

        print *, "U wind range: ", &
            minval(n_zero(:,:,col_u)), &
            maxval(n_zero(:,:,col_u))

        print *, "V wind range: ", &
            minval(n_zero(:,:,col_v)), &
            maxval(n_zero(:,:,col_v))

        print*, "array:", n_zero(1,1,col_utend)  ! GMG added debug print


        ! lorenzo calculate initial v_tend
        ! vtend calculation not complete.  sub returns 0 for now
        !dv/dt = -q*ustar - d(k + Phi)/dy
        call calculate_v_tendency( &
                n_zero(:,:,col_u), &
                n_zero(:,:,col_v), &
                n_zero(:,:,col_h), &
                idata(:,:,1), &
                r_f, grav, dx, dy, &
                n_zero(:,:,col_vtend))
        print *, "Timestep 1 and V tend: ", &
                maxval(abs(n_zero(:,:,col_vtend)))

        ! [ADDED FOR HTEND] calculate initial h_tend (dh/dt = -div(V*))
        call calculate_h_tendency( &
                n_zero(:,:,col_u), &
                n_zero(:,:,col_v), &
                n_zero(:,:,col_h), &
                dx, dy, &
                n_zero(:,:,col_htend))
        print *, "Timestep 1 and H tend: ", &
                maxval(abs(n_zero(:,:,col_htend)))


        ! This code is here as an example of how the data files for the steps
        ! can (should?) be written.  b_runsteps is false, so the code is skipped
        if (b_runsteps) then
            write(filename, '(A, I0, 5A)') &
                    './MK_TimeSteps_', a_resolution(i_outer), '_', date_str(5:8), &
                    '_', time_str(1:4), '.dat'
            open(12,file=filename,form='unformatted',action='write', &
                    access='direct',recl=i_recl)
            print*, "output for timesteps data: ", filename, i_recl
            n = 0       ! each write will add 1

            ! **** write out arrays
            n = n+1
            write(12,rec=n)n_zero(:,:,col_u)
            n = n + 1
            write(12,rec=n)n_zero(:,:,col_v)
            n = n + 1
            write(12,rec=n)n_zero(:,:,col_h)
            print*, "output file ", filename, "written for timestep 0"
            ! write CSV record
            i_elapsed = i_stepnum * i_deltat
            write(14, '(I0, ",", I0, ",", ES14.6, ",", ES14.6)') &
                    i_stepnum, i_elapsed, r_vorticity, r_kenergy
            print*, "csv values: ", i_stepnum, i_elapsed, r_vorticity, r_kenergy
        end if


        ! process timestep 1 -------------------------------------

        i_stepnum = i_stepnum +1

        ! mel timestep 1 zonal wind
        ! fwd Euler: u(1) = u(0) + dt * du/dt(0)
        n_one(:,:,col_u) = n_zero(:,:,col_u) + &
            real(i_deltat)*n_zero(:,:,col_utend)

        ! GMG - adding initial values for v and h to facilitate testing...
        n_one(:,:,col_v) = n_zero(:,:,col_v) +  &
            real(i_deltat)*n_zero(:,:,col_vtend)
        !Added by Nathan 11/30/26 for htend,
        ! fwd Euler: h(1) = h(0) + dt * dh/dt(0)
        n_one(:,:,col_h) = n_zero(:,:,col_h) + &
                real(i_deltat)*n_zero(:,:,col_htend)

        ! calculate u_tend at timestep 1, to be used in next timestep
        call calculate_u_tendency( &
            n_one(:,:,col_u), &
            n_one(:,:,col_v), &
            n_one(:,:,col_h), &
            idata(:,:,1), &
            r_f, grav, dx, dy, &
            n_one(:,:,col_utend))

        ! DEBUG for step 1 - PRINTING FOLLOWS:
        print *
        print *, "DEBUG INFO FOR TIMESTEP 2 (N_ONE)"

        print *, "Max absolute u tendency: ", &
            maxval(abs(n_one(:,:,col_utend)))

        print *, "Location of max absolute u tendency: ", &
            maxloc(abs(n_one(:,:,col_utend)))

        print *, "U tendency range: ", &
            minval(n_one(:,:,col_utend)), &
            maxval(n_one(:,:,col_utend))

        print *, "Maximum U wind change: ", &
            maxval(abs(n_one(:,:,col_u) &
            - n_zero(:,:,col_u)))

        ! initialize field diagnostics
        print *, "Height range: ", &
                minval(n_one(:,:,col_h)), &
                maxval(n_one(:,:,col_h))

        print *, "Topo range: ", &
                minval(idata(:,:,1)), &
                maxval(idata(:,:,1))

        print *, "Surface elevation range: ", &
                minval(n_one(:,:,col_h)+idata(:,:,1)), &
                maxval(n_one(:,:,col_h)+idata(:,:,1))

        print *, "U wind range: ", &
                minval(n_one(:,:,col_u)), &
                maxval(n_one(:,:,col_u))

        print *, "V wind range: ", &
                minval(n_one(:,:,col_v)), &
                maxval(n_one(:,:,col_v))

        print*, "array:", n_one(1,1,col_utend)  ! GMG added debug print

        print*, "array:", n_one(1,1,col_utend)   ! GMG added debug print
        ! timestep 1 diagnostic
        print *, "Timestep 2 U range: ", &
            minval(n_one(:,:,col_u)), &
            maxval(n_one(:,:,col_u))
        print *, "Timestep 2 and U tend: ", &
                maxval(abs(n_one(:,:,col_utend)))

        call calculate_v_tendency( &
                n_one(:,:,col_u), &
                n_one(:,:,col_v), &
                n_one(:,:,col_h), &
                idata(:,:,1), &
                r_f, grav, dx, dy, &
                n_one(:,:,col_vtend))
        print *, "Timestep 2 and V tend: ", &
                maxval(abs(n_one(:,:,col_vtend)))

        ! end mel timestep 1
        ! end lorenzo timestep 1

        ! end mel timestep 1

        print*, " timestep for resolution: ", a_resolution(i_outer), " = ", i_deltat

        ! This code is here as an example of how the data files for the steps
        ! can (should?) be written.  b_runsteps is false, so the code is skipped
        if (b_runsteps) then
            ! **** write out array n_one (timestep 1)
            n = n+1
            write(12,rec=n)n_one(:,:,col_u)
            n = n + 1
            write(12,rec=n)n_one(:,:,col_v)
            n = n + 1
            write(12,rec=n)n_one(:,:,col_h)
            print*, "output file ", filename, "written for timestep 1"
            ! calculate time elapsed adnd write csv record
            i_elapsed = i_stepnum * i_deltat
            write(14, '(I0, ",", I0, ",", ES14.6, ",", ES14.6)') &
                    i_stepnum, i_elapsed, r_vorticity, r_kenergy
            print*, "csv values: ", i_stepnum, i_elapsed, r_vorticity, r_kenergy
        end if
        ! ****************************************
        ! DEBUGGING stuff - remove when working
        ! print*, "array: ", n_zero(1,1, :)   ! print first row, all columns, I think
        !print*, "exiting"
        !close(12)
        !exit outerdo

        ! now process for timestep 2
        i_stepnum = i_stepnum + 1
        print*, " timestep for resolution: ", a_resolution(i_outer), " = ", i_deltat

        ! TEAM MEMBERS INSERT CODE HERE

        ! mel zonal timestep 2
        ! Fwd Euler 2: u(2) = u(1) + dt * du/dt(1)
        n_two(:,:,col_u) = n_one(:,:,col_u) + &
            real(i_deltat)*n_one(:,:,col_utend)

        ! GMG - adding initial values for v and h to facilitate testing...
        n_two(:,:,col_v) = n_one(:,:,col_v) + &
            real(i_deltat)*n_one(:,:,col_vtend)
        !  this will change when v calc code is ready
        n_two(:,:,col_h) = n_one(:,:,col_h)

        ! mel - calculate u_tend at timestep 2
        ! h is fluid depth; Phi is calculated in subroutine

        call calculate_u_tendency( &
            n_two(:,:,col_u), &
            n_two(:,:,col_v), &
            n_two(:,:,col_h), &
            idata(:,:,1), &
            r_f, grav, dx, dy, &
            n_two(:,:,col_utend))

        ! DEBUG for step 2 - PRINTING FOLLOWS:
        print *
        print *, "DEBUG INFO FOR TIMESTEP 2 (N_TWO)"

        print *, "Max absolute u tendency: ", &
            maxval(abs(n_two(:,:,col_utend)))

        print *, "Location of max absolute u tendency: ", &
            maxloc(abs(n_two(:,:,col_utend)))

        print *, "U tendency range: ", &
            minval(n_two(:,:,col_utend)), &
            maxval(n_two(:,:,col_utend))

        print *, "Maximum U wind change: ", &
            maxval(abs(n_two(:,:,col_u) &
            - n_one(:,:,col_u)))

        ! initialize field diagnostics
        print *, "Height range: ", &
                minval(n_two(:,:,col_h)), &
                maxval(n_two(:,:,col_h))

        print *, "Topo range: ", &
                minval(idata(:,:,1)), &
                maxval(idata(:,:,1))

        print *, "Surface elevation range: ", &
                minval(n_two(:,:,col_h)+idata(:,:,1)), &
                maxval(n_two(:,:,col_h)+idata(:,:,1))

        print *, "U wind range: ", &
                minval(n_two(:,:,col_u)), &
                maxval(n_two(:,:,col_u))

        print *, "V wind range: ", &
                minval(n_two(:,:,col_v)), &
                maxval(n_two(:,:,col_v))

        print*, "array:", n_two(1,1,col_utend)  ! GMG added debug print

        print*, "array:", n_two(1,1,col_utend)   ! GMG added debug print
        ! timestep 1 diagnostic
        print *, "Timestep 3 U range: ", &
                minval(n_two(:,:,col_u)), &
                maxval(n_two(:,:,col_u))
        print *, "Timestep 3 and U tend: ", &
                maxval(abs(n_two(:,:,col_utend)))


        ! calculate v_tend at timestep 2
        call calculate_v_tendency( &
                n_two(:,:,col_u), &
                n_two(:,:,col_v), &
                n_two(:,:,col_h), &
                idata(:,:,1), &
                r_f, grav, dx, dy, &
                n_two(:,:,col_vtend))
        ! end mel zonal wind timestep 2
        ! end lorenzo meridional wind timestep 2
        print *, "Timestep 3 and V tend: ", &
                maxval(abs(n_two(:,:,col_vtend)))

        ! Added by Nathan 11/30/26, calculate h_tend at timestep 2
        call calculate_h_tendency( &
                n_two(:,:,col_u), &
                n_two(:,:,col_v), &
                n_two(:,:,col_h), &
                dx, dy, &
                n_two(:,:,col_htend))
        print *, "Timestep 3 and H tend: ", &
                maxval(abs(n_two(:,:,col_htend)))
        ! end mel zonal wind timestep 2
        ! end lorenzo meridional wind timestep 2
        ! end Nathan fluid column depth timestep 2

        ! This code is for writing step 2.  It assumes file is still open
        if (b_runsteps) then
            print*, "outfile for timesteps setup: ", filename, i_recl
            ! **** write out array values for timestep 2
            n = n+1
            write(12,rec=n)n_two(:,:,col_u)
            n = n + 1
            write(12,rec=n)n_two(:,:,col_v)
            n = n + 1
            write(12,rec=n)n_two(:,:,col_h)
            print*, "output file ", filename, "written for timestep 2"
            ! write CSV record
            i_elapsed = i_stepnum * i_deltat
            write(14, '(I0, ",", I0, ",", ES14.6, ",", ES14.6)') &
                    i_stepnum, i_elapsed, r_vorticity, r_kenergy
            print*, "csv values: ", i_stepnum, i_elapsed, r_vorticity, r_kenergy
        end if

        ! notes on multiple variables in one array:
        ! Fortran stores arrays column-major, so in n_zero(i_nlon, i_nlat, 6)
        ! the first index (lon) varies fastest in the file, then lat.
        ! the varialbles from one column are printed in one record
        ! Written with rec=n, one record holds all 3 (or more) layers back to back:
        ! the full lon x lat grid for variable 1, then variable 2, and so on.

        ! now have three timesteps written out
        ! close(12)
        ! leave file open .. will continue writing as we go through timesteps

        ! ******** PART 3 ********
        ! this part will calculate values for timesteps 3 through n
        ! At the end copy array data backward to support Adams

        ! mel - zonal wind, AB3
        ! u(n+1) = u(n) + dt*[23/12*F(n)
        !                  - 4/3*F(n-1) + 5/12*F(n-2)]

        ! NOTE - this will be the top of the DO Loop for all remaining steps
        mainsteps: do i = 1, i_max_steps

            i_stepnum = i_stepnum + 1

            n_steps(:,:,col_u) = n_two(:,:,col_u) + &
                real(i_deltat)*( &
                (23.0/12.0)*n_two(:,:,col_utend) &
                - (4.0/3.0)*n_one(:,:,col_utend) &
                + (5.0/12.0)*n_zero(:,:,col_utend))

            n_steps(:,:,col_v) = n_two(:,:,col_v) + &
                real(i_deltat)*( &
                (23.0/12.0)*n_two(:,:,col_vtend) &
                - (4.0/3.0)*n_one(:,:,col_vtend) &
                + (5.0/12.0)*n_zero(:,:,col_vtend))

            n_steps(:,:,col_h) = n_two(:,:,col_h) + &
                real(i_deltat)*( &
                (23.0/12.0)*n_two(:,:,col_htend) &
                - (4.0/3.0)*n_one(:,:,col_htend) &
                + (5.0/12.0)*n_zero(:,:,col_htend))

            ! mel - calculate new u tendency
            ! Enable after updated v and h fields are available

            call calculate_u_tendency( &
                 n_steps(:,:,col_u), &
                 n_steps(:,:,col_v), &
                 n_steps(:,:,col_h), &
                 idata(:,:,1), &
                 r_f, grav, dx, dy, &
                 n_steps(:,:,col_utend))

            print *
            print *, "******* TIMESTEP: ", i_stepnum, " and U tendency ", &
                maxval(abs(n_steps(:,:,col_utend)))
            print *, "AB3 U wind range: ", &
                minval(n_steps(:,:,col_u)), &
                maxval(n_steps(:,:,col_u))

            print *, "AB3 maximum U wind change: ", &
                maxval(abs(n_steps(:,:,col_u) &
                - n_two(:,:,col_u)))

            ! end mel zonal wind AB3

            ! Gary - place holder for Lorenzo's code
            ! calculate v_tend at timestep 2
            call calculate_v_tendency( &
                    n_steps(:,:,col_u), &
                    n_steps(:,:,col_v), &
                    n_steps(:,:,col_h), &
                    idata(:,:,1), &
                    r_f, grav, dx, dy, &
                    n_steps(:,:,col_vtend))
            ! end mel zonal wind timestep 2
            ! end lorenzo meridional wind timestep 2
            print *, "Timestep ", i_stepnum, " and V tend: ", &
                    maxval(abs(n_steps(:,:,col_vtend)))

            print *
            print *, "AB3 V wind range: ", &
                    minval(n_steps(:,:,col_v)), &
                    maxval(n_steps(:,:,col_v))

            print *, "AB3 maximum V wind change: ", &
                    maxval(abs(n_steps(:,:,col_v) &
                            - n_two(:,:,col_v)))

            ! Added by Nathan 11/30/26, calculate h_tend for AB3 mainsteps
            call calculate_h_tendency( &
                    n_steps(:,:,col_u), &
                    n_steps(:,:,col_v), &
                    n_steps(:,:,col_h), &
                    dx, dy, &
                    n_steps(:,:,col_htend))
            print *, "Timestep ", i_stepnum, " and H tend: ", &
                    maxval(abs(n_steps(:,:,col_htend)))

            print *, "AB3 H range: ", &
                    minval(n_steps(:,:,col_h)), &
                    maxval(n_steps(:,:,col_h))

            print *, "AB3 maximum H change: ", &
                    maxval(abs(n_steps(:,:,col_h) &
                            - n_two(:,:,col_h)))

            ! NOW WRITE OUT DATA FOR THIS STEP IF NEEDED (EVERY n STEPS)

            ! This code is for writing step 2.  It assumes file is still open
            if (mod(i_stepnum, (i_max_steps/100)) == 0) then
                print*, "outfile for timestep: ", i_stepnum, filename, i_recl
                ! **** write out array values for timestep 2
                n = n+1
                write(12,rec=n)n_steps(:,:,col_u)
                n = n + 1
                write(12,rec=n)n_steps(:,:,col_v)
                n = n + 1
                write(12,rec=n)n_steps(:,:,col_h)
                print*, "output file ", filename, "written for timestep ", i_stepnum
                write_counter = write_counter + 1
                ! now write the CSV record
                ! I0  = integer using as few characters as needed (no padding spaces)
                ! ES14.6 = real in scientific notation (like 1.234560E-05), which is safe for very small values
                ! "," between items are literal commas
                i_elapsed = i_stepnum * i_deltat
                write(14, '(I0, ",", I0, ",", ES14.6, ",", ES14.6)') &
                        i_stepnum, i_elapsed, r_vorticity, r_kenergy
                print*, "csv values: ", i_stepnum, i_elapsed, r_vorticity, r_kenergy
                ! flush forces the data onto disk now. Without it, Fortran holds lines in a
                ! buffer, and a run that crashes or blows up can lose the last ones.
                flush(14)
            end if

            ! COPY EACH ARRAY BACK ONE STEP
            n_zero = n_one
            n_one = n_two
            n_two = n_steps

        end do mainsteps

        ! END OF DO LOOP
        print *
        print *, "ALL STEPS PROCESSED - STOPPING NOW"
        print *, "Write counter = ", write_counter

        ! ******* WRAP UP
        close(12)   ! data file
        close(14)   ! CSV file
        deallocate(n_zero, n_one, n_two, n_steps, idata)
        print*, " **** finished outer loop for iouter: ", i_outer
    end do outerdo         ! outer do loop

!    end program ShallowWater_v4

contains

SUBROUTINE get_parameters(i_res, i_timestep, i_totalsteps)
    ! this routine asks user to input resolution and timestep
    implicit none
    integer, intent(out) :: i_res, i_timestep, i_totalsteps
    integer ios

    do                                     ! a "do" with no counter loops forever until we exit
        write(*, '(A)') "resolution is typically 125, 250 or 500, "
        write(*, '(A)', advance='no') 'Enter resolution (100-600): '
        read(*, *, iostat=ios) i_res       ! ios = 0 means the read worked

        if (ios < 0) then                  ! negative = end of input (e.g. input was redirected from a file)
            print *, 'No more input; stopping.'
            stop                           ! without this, the loop would repeat forever
        end if

        if (ios == 0) then                 ! it was a valid integer; now check the range
            if (i_res >= 100 .and. i_res <= 600) exit    ! good value: leave the loop
            print *, 'Value must be between 100 and 600.'
        else                               ! positive = the text wasn't a valid integer
            print *, 'That was not a valid integer.'
        end if
    end do

    do                                     ! a "do" with no counter loops forever until we exit
        write(*, '(A)') "arakawa timesteps are 10 min (500km), 5 min (250km) and 25 min 125km)"
        write(*, '(A)') "however these timesteps may cause the model to blow up."
        write(*, '(A)') " timesteps of 600, 120 and 120 are recommended"
        write(*, '(A)', advance='no') 'Enter resolution (100-600): '
        read(*, *, iostat=ios) i_timestep       ! ios = 0 means the read worked

        if (ios < 0) then                  ! negative = end of input (e.g. input was redirected from a file)
            print *, 'No more input; stopping.'
            stop                           ! without this, the loop would repeat forever
        end if

        if (ios == 0) then                 ! it was a valid integer; now check the range
            if (i_res >= 100 .and. i_res <= 600) exit    ! good value: leave the loop
            print *, 'Value must be between 100 and 600.'
        else                               ! positive = the text wasn't a valid integer
            print *, 'That was not a valid integer.'
        end if
    end do

    do                                     ! a "do" with no counter loops forever until we exit
        write(*, '(A)') "enter total number of steps to run"
        write(*, '(A)') "5000 steps is normally used"
        write(*, '(A)', advance='no') 'Enter resolution (100-10000): '
        read(*, *, iostat=ios) i_totalsteps       ! ios = 0 means the read worked

        if (ios < 0) then                  ! negative = end of input (e.g. input was redirected from a file)
            print *, 'No more input; stopping.'
            stop                           ! without this, the loop would repeat forever
        end if

        if (ios == 0) then                 ! it was a valid integer; now check the range
            if (i_res >= 10 .and. i_res <= 11000) exit    ! good value: leave the loop
            print *, 'Value must be between 10 and 11000.'
        else                               ! positive = the text wasn't a valid integer
            print *, 'That was not a valid integer.'
        end if
    end do
END SUBROUTINE get_parameters


SUBROUTINE calc_Hs(long, n, i_mtnstart, i_mtnend, r_Hs)
    implicit none
    integer, intent(in) :: long
    integer, intent(in) :: n, i_mtnstart, i_mtnend
    real, intent(out)  :: r_Hs
    real :: r_deltalong
    integer :: r_slopewidth
    integer :: i_ridge_long = 3000    ! longitude for ridge
    integer :: i_temp

    r_slopewidth = real(((i_mtnend - i_mtnstart)/2))
    if (long <= i_ridge_long) then
        i_temp = long-i_mtnstart
        print*, "long-i_mtnstart: ", i_temp
        !i_temp = i_temp / i_resolution
        !print*, "long - i_mtnstart) / i_resolution: ", i_temp
        r_Hs = ((real(long) - real(i_mtnstart)) / r_slopewidth) * 2000
        print*, "r_Hs: ", r_Hs
    else
        r_Hs = ((real(i_mtnend) - real(long)) / r_slopewidth) * 2000
    end if
END SUBROUTINE calc_Hs

! mel - zonal wind tendency
! A&L eqns 3.5 and 3.34

! c-grid storage?
! h(i,j) : cell center
! u(i,j) : west face of cell
! v(i,j) : south face of cell
! q(i,j) : southwest corner of cell

! last lon column duplicates first.
! follow Gary's time-stepping interface.

SUBROUTINE calculate_u_tendency(u, v, h, hs, f, g, dx, dy, utend)

    implicit none

    real, intent(in) :: u(:,:), v(:,:), h(:,:), hs(:,:)
    real, intent(in) :: f, g, dx, dy
    real, intent(out) :: utend(:,:)

    integer :: nx, ny
    integer :: i, j, ip, im
    real :: h_q, zeta
    real :: alpha, beta, gamma, delta
    real :: eps_right, eps_left
    real :: pv_flux, grad_energy

    ! mel - momentum diagnostics

    real :: max_pv_flux, max_grad_energy

    real, allocatable :: q_grid(:,:)
    real, allocatable :: u_flux(:,:), v_flux(:,:)
    real, allocatable :: energy(:,:)

    nx = size(u,1)
    ny = size(u,2)

    utend = 0.0

! initialize momentum diagnostics

    max_pv_flux = 0.0
    max_grad_energy = 0.0

    if (nx < 4 .or. ny < 4) then
        error stop "Grid too small for u tendency"
    end if

    if (dx <= 0.0 .or. dy <= 0.0) then
        error stop "Invalid grid spacing"
    end if

    allocate(q_grid(nx,ny))
    allocate(u_flux(nx,ny),v_flux(nx,ny))
    allocate(energy(nx,ny))

    q_grid = 0.0
    u_flux = 0.0
    v_flux = 0.0
    energy = 0.0

    ! potential vort and c-grid
    ! interior PV points

    do j = 2, ny-1
        do i = 1, nx-1

            im = i-1
            if (im < 1) im = nx-1

            zeta = (v(i,j)-v(im,j))/dx &
                 - (u(i,j)-u(i,j-1))/dy

            h_q = 0.25*(h(im,j-1)+h(i,j-1) &
                  + h(im,j)+h(i,j))

            if (h_q <= 0.0) then
                print*, "negative h_q and i,j: ", h_q, j, i
                error stop "Nonpositive depth at PV point"
            end if

            q_grid(i,j) = (f+zeta)/h_q

        end do
    end do

    ! northern and southern PV boundaries
    ! assume zero relative vorticity at walls

    do i = 1, nx-1

        im = i-1
        if (im < 1) im = nx-1

        ! southern boundary
        h_q = 0.5*(h(im,1)+h(i,1))

        if (h_q <= 0.0) then
            error stop "Nonpositive southern boundary depth"
        end if

        q_grid(i,1) = f/h_q

        ! northern boundary
        h_q = 0.5*(h(im,ny-1)+h(i,ny-1))

        if (h_q <= 0.0) then
            error stop "Nonpositive northern boundary depth"
        end if

        q_grid(i,ny) = f/h_q

    end do

    ! periodic longitude
    q_grid(nx,:) = q_grid(1,:)

    ! staggered zonal mass fluxes

    do j = 1, ny-1
        do i = 1, nx-1

            im = i-1
            if (im < 1) im = nx-1

            u_flux(i,j) = &
                0.5*(h(im,j)+h(i,j))*u(i,j)

        end do
    end do

    ! staggered meridional mass fluxes
    ! required for zonal momentum equation

    do j = 2, ny-1
        do i = 1, nx-1

            v_flux(i,j) = &
                0.5*(h(i,j-1)+h(i,j))*v(i,j)

        end do
    end do

    ! no normal mass flux through latitude boundaries
    v_flux(:,1) = 0.0
    v_flux(:,ny) = 0.0

    ! periodic longitude
    u_flux(nx,:) = u_flux(1,:)
    v_flux(nx,:) = v_flux(1,:)

    ! kinetic and geopotential energy at cell centers

    do j = 1, ny-1
        do i = 1, nx-1

            ip = i+1

            energy(i,j) = &
                0.25*(u(i,j)**2+u(ip,j)**2 &
                + v(i,j)**2+v(i,j+1)**2) &
                + g*(h(i,j)+hs(i,j))

        end do
    end do

    ! periodic longitude
    energy(nx,:) = energy(1,:)

    ! AL zonal momentum equation
    ! 3.5, coefficients from 3.34
    ! calculate zonal wind tendencies

    do j = 1, ny-1
        do i = 1, nx-1

            ip = i+1
            im = i-1
            if (im < 1) im = nx-1
 
            ! alpha
            alpha = ( &
                2.0*q_grid(ip,j+1) &
                + q_grid(i,j+1) &
                + 2.0*q_grid(i,j) &
                + q_grid(ip,j))/24.0

            ! beta
            beta = ( &
                q_grid(i,j+1) &
                + 2.0*q_grid(im,j+1) &
                + q_grid(im,j) &
                + 2.0*q_grid(i,j))/24.0

            ! gamma
            gamma = ( &
                2.0*q_grid(i,j+1) &
                + q_grid(im,j+1) &
                + 2.0*q_grid(im,j) &
                + q_grid(i,j))/24.0

            ! delta
            delta = ( &
                q_grid(ip,j+1) &
                + 2.0*q_grid(i,j+1) &
                + q_grid(i,j) &
                + 2.0*q_grid(ip,j))/24.0

            ! epsilon at right u-flux point
            eps_right = ( &
                q_grid(ip,j+1) &
                + q_grid(i,j+1) &
                - q_grid(i,j) &
                - q_grid(ip,j))/24.0

            ! epsilon at left u-flux point
            eps_left = ( &
                q_grid(i,j+1) &
                + q_grid(im,j+1) &
                - q_grid(im,j) &
                - q_grid(i,j))/24.0

            ! weighted potential vort flux: Eq. 3.5
            pv_flux = &
                alpha*v_flux(i,j+1) &
                + beta*v_flux(im,j+1) &
                + gamma*v_flux(im,j) &
                + delta*v_flux(i,j) &
                - eps_right*u_flux(ip,j) &
                + eps_left*u_flux(im,j)

            ! gradient of kinetic energy
            ! plus geopotential at the u point
            grad_energy = &
                (energy(i,j)-energy(im,j))/dx

            ! zonal tend
            utend(i,j) = pv_flux-grad_energy

            ! mel - track individual momentum terms
            max_pv_flux = &
                max(max_pv_flux,abs(pv_flux))

            max_grad_energy = &
                max(max_grad_energy,abs(grad_energy))

        end do
    end do

    ! periodic longitude endpoint
    utend(nx,:) = utend(1,:)

    ! mel - momentum diagnostics
    print *, "Max absolute U PV flux: ", &
        max_pv_flux

    print *, "Max absolute U energy gradient: ", &
        max_grad_energy

    print *, "Max absolute U tendency: ", &
        maxval(abs(utend))

    ! release temporary arrays
    deallocate(q_grid)
    deallocate(u_flux,v_flux)
    deallocate(energy)

END SUBROUTINE calculate_u_tendency



!lorenzo
!A&L equations 3.6 & 3.34

SUBROUTINE calculate_v_tendency (u,v,h,hs,f,g,dx,dy,vtend)
    implicit none
    real, intent(in) :: u(:,:), v(:,:), h(:,:), hs(:,:)
    real, intent(in) :: f, g, dx, dy
    real, intent(out) :: vtend(:,:)

    integer :: i, j, ip, im, jp, jm
    integer :: nx, ny
    real :: zeta, h_q
    real :: gamma_ip, delta_i, alpha_jm, beta_ip_jm
    real :: phi_down, phi_up
    real :: grad_energy, pv_flux

    !momentum diagnostic
    real :: max_pv_flux, max_grad_energy

    real, allocatable :: q_grid(:,:)
    real, allocatable :: u_flux(:,:), v_flux(:,:)
    real, allocatable :: energy(:,:)

    nx = size(u,1)
    ny = size(u,2)

    vtend = 0.0    ! initial value

    max_pv_flux = 0.0
    max_grad_energy = 0.0

    if (nx < 4 .or. ny<4) then
    error stop "Grid too small for v tendency"
    end if

    if (dx <= 0.0 .or. dy <= 0.0) then
    error stop "Invalid grid spacing"
    end if

    allocate(q_grid(nx,ny))
    allocate(u_flux(nx,ny), v_flux(nx, ny))
    allocate(energy(nx,ny))

    q_grid = 0.0
    u_flux = 0.0
    v_flux = 0.0
    energy = 0.0

    !potential vorticity at c grid
    !interior pv points
    do j = 2, ny - 1
    do i = 1, nx - 1
        im = i - 1
        if (im<1) im = nx - 1

        zeta = (v(i,j) - v(im,j)) / dx &
         - (u(i,j) - u(i,j-1)) / dy
        h_q = 0.25 * (h(im,j-1) + h(i,j-1) &
            + h(im,j) + h(i,j))
        if (h_q <= 0.0) then
        error stop "Nonpositive depth at PV point"
        end if

        q_grid(i,j) = (f + zeta) / h_q
    end do
    end do

    !north and south PV boundaries
    !assume 0 relative vorticity at walls
    do i = 1, nx - 1
    im = i - 1
    if (im < 1) im = nx - 1

    !southern boundary (j=1)
    h_q = 0.5 * (h(im,1) + h(i,1))
    if (h_q <= 0.0) error stop "Nonpositive southern boundary depth"
    q_grid(i,1) = f / h_q

    !Northern boundary (j=ny)
    h_q = 0.5 * (h(im,ny-1) + h(i,ny-1))
    if (h_q <= 0.0) error stop "Nonpositive northern boundary depth"
    q_grid(i,ny) = f / h_q
    end do

    !periodic longitude
    q_grid(nx,:) = q_grid(1,:)

    !staggered zonal mass flux
    !required for meridional momentum equation
    do j =1, ny - 1
    do i = 1, nx - 1
        im = i - 1
        if (im < 1) im = (nx - 1)

        u_flux(i,j) = 0.5 * (h(im,j) + h(i,j)) * u(i,j)
    end do
    end do

    !staggered meridional mass flux
    do j = 2, ny -1
    do i = 1, nx - 1
        v_flux(i,j) = 0.5 * (h(i,j-1) + h(i,j)) * v(i,j)
    end do
    end do

    !no normal mass flux through latitude boundaries
    v_flux(:,1)  = 0.0
    v_flux(:,ny) = 0.0

    !periodic longitude
    u_flux(nx,:) = u_flux(1,:)
    v_flux(nx,:) = v_flux(1,:)

    !kinetic and geopotential energy at cell centers
    do j = 1, ny - 1
    do i = 1, nx - 1
        ip = i + 1

        energy(i,j) = 0.25 * (u(i,j)**2 + u(ip,j)**2 &
                + v(i,j)**2 + v(i,j+1)**2) &
                + g * (h(i,j) + hs(i,j))
    end do
    end do

    !periodic longitude
    energy(nx,:) = energy(1,:)

    !meridional momentum
    !3.6, coefficients from 3.34
    do j = 2, ny - 1
    jp = j + 1
    jm = j - 1

    do i = 1, nx - 1
        ip = i + 1

        !gamma
        gamma_ip = (2.0 * q_grid(ip,jp) &
            + q_grid(i,jp) &
            + 2.0 * q_grid(i,j) &
            + q_grid(ip,j)) / 24.0

        !delta
        delta_i = (q_grid(ip,jp) &
            + 2.0 * q_grid(i,jp) &
            + q_grid (i,j) &
            + 2.0 * q_grid (ip,j)) / 24.0

        !alpha
        alpha_jm = (2.0 * q_grid(ip,j) &
            + q_grid(i,j) &
            + 2.0 * q_grid(i,jm) &
            + q_grid(ip,jm)) / 24.0

        !beta
        beta_ip_jm = (q_grid(ip,j) &
            + 2.0 * q_grid(i,j) &
            + q_grid(i,jm) &
            + 2.0 * q_grid(ip,jm)) / 24.0

        !phi
        phi_up = (-q_grid(ip,jp) &
            + q_grid(i,jp) &
            + q_grid(i,j)   &
            - q_grid(ip,j)) / 24.0

        !phi
        phi_down = (-q_grid(ip,j) &
            + q_grid(i,j) &
            + q_grid(i,jm) &
            - q_grid(ip,jm)) / 24.0

        !potential vorticity 3.6
        pv_flux = - gamma_ip * u_flux(ip,j) &
            - delta_i * u_flux(i,j)   &
                    - alpha_jm * u_flux(i,jm)  &
                        - beta_ip_jm * u_flux(ip,jm) &
                        - phi_up * v_flux(i,jp)  &
                        + phi_down * v_flux(i,jm)

            !meridional gradient of K + phi
            grad_energy = (energy(i,j) - energy(i,jm)) / dy

            !meridional wind tendency
            vtend(i,j) = pv_flux - grad_energy

        max_pv_flux = max(max_pv_flux, abs(pv_flux))
        max_grad_energy = max(max_grad_energy, abs(grad_energy))

        end do
    end do

    !boundary v=0 at y=0 and y=ny
    vtend(:,1) = 0.0
    vtend(:,ny) = 0.0

    !periodic x boundary
    vtend(nx,:) = vtend(1,:)

    print*, "Max absolute V PV flux:", max_pv_flux
    print*, "Max absolute V energy gradient:", max_grad_energy
    print*, "Max absolute V tendency:", maxval(abs(vtend))

    deallocate(q_grid)
    deallocate(u_flux, v_flux)
    deallocate(energy)

END SUBROUTINE calculate_v_tendency


! Added by Nathan 11/30/26, Continuity equation: dh/dt = -div(V*)
! Arakawa & Lamb (1981) Eqs. (3.1)-(3.4), (3.36)-(3.37)
! C-grid staggering matching calculate_u_tendency
SUBROUTINE calculate_h_tendency(u, v, h, dx, dy, htend)
    implicit none
    real, intent(in) :: u(:,:), v(:,:), h(:,:)
    real, intent(in) :: dx, dy
    real, intent(out) :: htend(:,:)

    integer :: nx, ny
    integer :: i, j, ip, im
    real, allocatable :: u_flux(:,:), v_flux(:,:)

    nx = size(h, 1)
    ny = size(h, 2)

    htend = 0.0

    if (nx < 4 .or. ny < 4) then
        error stop "Grid too small for h tendency"
    end if

    if (dx <= 0.0 .or. dy <= 0.0) then
        error stop "Invalid grid spacing"
    end if

    allocate(u_flux(nx, ny), v_flux(nx, ny))
    u_flux = 0.0
    v_flux = 0.0

    ! Zonal mass flux u* = h^(u) * u at west cell faces
    do j = 1, ny
        do i = 1, nx-1
            im = i - 1
            if (im < 1) im = nx - 1
            u_flux(i, j) = 0.5 * (h(im, j) + h(i, j)) * u(i, j)
        end do
    end do
    u_flux(nx, :) = u_flux(1, :)

    ! Meridional mass flux v* = h^(v) * v at south cell faces
    ! Rigid wall BC: v = 0 at j = 1 and j = ny -> v_flux = 0 at boundaries
    do j = 2, ny-1
        do i = 1, nx-1
            v_flux(i, j) = 0.5 * (h(i, j-1) + h(i, j)) * v(i, j)
        end do
    end do
    v_flux(nx, :) = v_flux(1, :)

    ! Flux divergence at cell centers: dh/dt = -((u*_e - u*_w)/dx + (v*_n - v*_s)/dy)
    do j = 1, ny-1
        do i = 1, nx-1
            ip = i + 1
            htend(i, j) = -( (u_flux(ip, j) - u_flux(i, j)) / dx &
                    + (v_flux(i, j+1) - v_flux(i, j)) / dy )
        end do
    end do

    ! Periodic x boundary
    htend(nx, :) = htend(1, :)

    deallocate(u_flux, v_flux)

END SUBROUTINE calculate_h_tendency


end program ShallowWater_v11
