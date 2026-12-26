! **************************************************************************************************
!                                ____________________  ___   ________ __
!                               / ____/  _/_  __/ __ \/   | / ____/ //_/
!                              / /_   / /  / / / /_/ / /| |/ /   / ,<
!                             / __/ _/ /  / / / ____/ ___ / /___/ /| |
!                            /_/   /___/ /_/ /_/   /_/  |_\____/_/ |_|
!
!                                     A Curve Fitting Package
!
!   Refactored by Federico Perini, 10/6/2022
!   Based on the netlib library by Paul Dierckx
!
!   References :
!     - C. De Boor, "On calculating with b-splines", J Approx Theory 6 (1972) 50-62
!     - M. G. Cox, "The numerical evaluation of b-splines", J Inst Maths Applics 10 (1972) 134-149
!     - P. Dierckx, "Curve and surface fitting with splines", Monographs on numerical analysis,
!                    Oxford university press, 1993.
!
! **************************************************************************************************
module fitpack_curve_tests
    use fitpack
    use fitpack_core
    use fitpack_fitters, only: grow_workspace
    use fitpack_test_data, only: dapola,dasphe,daregr_x,daregr_y,daregr_z,dapogr, &
                                 daspgr_r,daspgr_u,daspgr_v,dapasu
    use fitpack_core_c, only: splint_c,fourco_c,sproot_c,surfit_c,regrid_c,polar_c,pogrid_c, &
                              sphere_c,spgrid_c,parsur_c,bispeu_c,bispev_c,parder_c
    use iso_c_binding, only: c_int8_t,c_funloc,c_associated
    use ieee_arithmetic, only: ieee_is_nan,ieee_value,ieee_quiet_nan,ieee_positive_inf
    use iso_fortran_env, only: output_unit,int64


    implicit none
    private

    public :: test_sine_fit
    public :: test_zeros
    public :: test_zeros_and_fourier_degrees
    public :: test_zeros_every_degree
    public :: test_sprootk_special_zeros
    public :: test_sprootk_random_splines
    public :: test_periodic_fit
    public :: test_periodic_degrees
    public :: test_parametric_fit
    public :: test_closed_fit
    public :: test_polar_fit
    public :: test_polar_boundary
    public :: test_sphere_fit
    public :: test_gridded_fit
    public :: test_constrained_curve
    public :: test_gridded_polar
    public :: test_gridded_sphere
    public :: test_parametric_surface
    public :: test_fpknot_crash
    public :: test_curve_comm_roundtrip
    public :: test_comm_roundtrips
    public :: test_comm_packed_arrays
    public :: test_comm_repeatable
    public :: test_core_c_names
    public :: test_eval_without_fit
    public :: test_all_results_without_fit
    public :: test_umbrella_api
    public :: test_convex_fit
    public :: test_convex_least_squares
    public :: test_insert_knot
    public :: test_insert_knot_periodic
    public :: test_insert_many_knots
    public :: test_cross_section_operations
    public :: test_surface_integral
    public :: test_cross_section
    public :: test_derivative_spline
    public :: test_grid_surface_scattered_eval
    public :: test_derivative_order_guard
    public :: test_fit_weight_guard
    public :: test_fit_degree_guard
    public :: test_rank_deficient_fit
    public :: test_outside_support
    public :: test_dfdx_outside_support
    public :: test_eval_order_independent
    public :: test_grow_workspace
    public :: test_surface_knot_space
    public :: test_fine_grid_evaluation
    public :: test_grid_shape_mismatch
    public :: test_least_squares_one_pass
    public :: test_polar_comm_boundary
    public :: test_fourier_precision
    public :: test_periodic_end_knots
    public :: test_grid_knot_counts
    public :: test_continued_pole_fit
    public :: test_least_squares_pole_flags
    public :: test_grid_class_pole_values
    public :: test_pole_residuals
    public :: test_refused_least_squares
    public :: test_evaluation_keeps_fit_state
    public :: test_surfit_workspace
    public :: test_end_conditions
    public :: test_end_conditions_polynomial
    public :: test_end_conditions_operations
    public :: test_taut_spline
    public :: test_taut_polynomial
    public :: test_taut_operations


    contains

    ! This test reproduces https://github.com/scipy/scipy/issues/3691
    logical function test_fpknot_crash() result(success)
       
       integer(FP_SIZE) :: j,ierr
       type(fitpack_curve) :: spline
       real(FP_REAL), parameter :: x(*) = [(j, j=0,108)]
       real(FP_REAL), parameter :: y(*) = [ &
            0., 0., 0., 0., 0., 10.9, 0., 11., 0., &
            0., 0., 10.9, 0., 0., 0., 0., 0., 0., &
            10.9, 0., 0., 0., 11., 0., 0., 0., 10.9, &
            0., 0., 0., 10.5, 0., 0., 0., 10.7, 0., &
            0., 0., 11., 0., 0., 0., 0., 0., 0., &
            10.9, 0., 0., 10.7, 0., 0., 0., 10.6, 0., &
            0., 0., 10.5, 0., 0., 10.7, 0., 0., 10.5, &
            0., 0., 11.5, 0., 0., 0., 10.7, 0., 0., &
            10.7, 0., 0., 10.9, 0., 0., 10.8, 0., 0., &
            0., 10.7, 0., 0., 10.6, 0., 0., 0., 10.4, &
            0., 0., 10.6, 0., 0., 10.5, 0., 0., 0., &
            10.7, 0., 0., 0., 10.4, 0., 0., 0., 10.8, 0. ]
  
       
       ierr = spline%new_fit(x,y,order=1)
       
       success = FITPACK_SUCCESS(ierr)
    
    end function test_fpknot_crash

    ! Test parametric curve with constraints
    logical function test_constrained_curve(iunit) result(success)
       integer, optional, intent(in) :: iunit

       integer :: useUnit,ierr,loop,i
       type(fitpack_constrained_curve) :: curve
       integer, parameter :: m    = 31
       integer, parameter :: idim = 2
       real(FP_REAL) :: x(idim,m),ddx_begin(2,0:2),ddx_end(2,0:2)
       real(FP_REAL), allocatable :: w(:),ybegin(:,:),yend(:,:),u(:)
       character(64) :: whereAt

       success = .true.
       if (present(iunit)) then
          useUnit = iunit
       else
          useUnit = output_unit
       end if

       ! Curve coordinates (2D)
       x(1,:) = [-3.109,-2.188,-1.351,-0.605,0.093,0.451,0.652,0.701,0.518,0.277,0.008,-0.291,-0.562,-0.679,&
                 -0.637,-0.425,-0.049,0.575,1.334,2.167,3.206,4.099,4.872,5.710,6.330,6.741,6.928,6.965,6.842,&
                 6.593,6.269]
       x(2,:) = [3.040,2.876,2.634,2.183,1.586,1.010,0.382,-0.218,-0.632,-0.879,-0.981,-0.886,-0.642,-0.195,&
                 0.373,1.070,1.607,2.165,2.618,2.905,2.991,2.897,2.615,2.164,1.617,0.977,0.383,-0.194,-0.665,&
                 -0.901,-1.010]

       ! Data and derivatives at the extremes (point, 1st, 2nd derivative)
       ddx_begin = reshape([-pi,three,  three,zero,  zero,-two],[2,3])
       ddx_end   = reshape([pi2,-one,  -one,zero,  zero,two],[2,3])

       ! weights: 1/sigma with sigma an estimate of the standard deviation of the data points.
       allocate(w(m),source=one/0.04_FP_REAL)

       ! Set up the parameter values for the data points
       u = linspace(zero,3*pi,m)

       do loop=1,6

          select case (loop)


             case (1) ! the smoothing factor is chosen as s = m
                ierr = curve%new_fit(x,u=u,w=w,smoothing=real(m,FP_REAL))
                whereAt = 'no constraints'

             case (2) ! Fix end points

                call curve%set_constraints(ddx_begin(:,0:0),ddx_end(:,0:0),ierr)
                ierr = curve%fit(smoothing=real(m,FP_REAL))
                whereAt = 'fix points only'

             case (3) ! Fix points, 1st derivative (begin)

                call curve%set_constraints(ddx_begin(:,0:1),ddx_end(:,0:0),ierr)
                ierr = curve%fit(smoothing=real(m,FP_REAL))
                whereAt = 'fix points + 1st derivative (left)'

             case (4) ! Fix both first derivatives

                call curve%set_constraints(ddx_begin(:,0:1),ddx_end(:,0:1),ierr)
                ierr = curve%fit(smoothing=real(m,FP_REAL))
                whereAt = 'fix points + 1st derivative (both)'

             case (5)

                whereAt = 'quintic spline, 2st derivative constraints (both)'
                call curve%set_constraints(ddx_begin(:,0:2),ddx_end(:,0:2),ierr)
                ierr = curve%fit(smoothing=real(m,FP_REAL),order=5)

             case (6) ! Reduce smoothing

                whereAt = 'quintic spline, 2st derivative constraints (both), s=26'
                ierr = curve%fit(smoothing=26.0_FP_REAL,order=5)

             case (7)

                whereAt = ''
!                ! finally we also calculate a least-squares curve with specified knots
!                iopt = -1
!                j = k+2
!                set_knots: do l=1,5
!                   ai = l-2
!                   t(j) = ai*pi*half
!                   j = j+1
!                end do set_knots
!                n = 7+2*k

          end select

          if (.not.FITPACK_SUCCESS(ierr)) then
              success = .false.
              write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
              exit
          end if

          ! Calculate derivatives at the begin point.
          ybegin = curve%dfdx_all(curve%ubegin,ierr)
          write(useUnit,960) trim(whereAt)
          do i=0,curve%order
             write(useUnit,970) i,ybegin(:,i+1)
          end do

          ! Calculate derivatives at the end point
          yend = curve%dfdx_all(curve%uend,ierr)
          write(useUnit,965) trim(whereAt)
          do i=0,curve%order
             write(useUnit,970) i,yend(:,i+1)
          end do

          if (.not.FITPACK_SUCCESS(ierr)) then
              success = .false.
              write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
              exit
          end if

          ! Verify the constraints
          select case (loop)
             case (2)
               if (.not.maxval(abs(ybegin(:,1)-ddx_begin(:,0)))<smallnum06) success = .false.
               if (.not.maxval(abs(  yend(:,1)-ddx_end  (:,0)))<smallnum06) success = .false.
             case (3)
               if (.not.maxval(abs(ybegin(:,1:2)-ddx_begin(:,0:1)))<smallnum06) success = .false.
               if (.not.maxval(abs(  yend(:,1)-ddx_end  (:,0)))<smallnum06)     success = .false.
             case (4)
               if (.not.maxval(abs(ybegin(:,1:2)-ddx_begin(:,0:1)))<smallnum06) success = .false.
               if (.not.maxval(abs(  yend(:,1:2)-ddx_end  (:,0:1)))<smallnum06) success = .false.
             case (5:)
               if (.not.maxval(abs(ybegin(:,1:3)-ddx_begin(:,0:2)))<smallnum06) success = .false.
               if (.not.maxval(abs(  yend(:,1:3)-ddx_end  (:,0:2)))<smallnum06) success = .false.
          end select

          if (.not.success) then
              write(useUnit,1000) loop,'Constraints failed accuracy test'
              exit
          end if

       end do

        960 format('[test_constrained_curve] begin point (',a,'): ')
        965 format('[test_constrained_curve] endpoint (',a,'): ')
        970 format(5x,'order=',i2,2f9.4)
       1000 format('[test_constrained_curve] test ',i0,' failed: ',a)

    end function test_constrained_curve

    ! Test closed parametric curve
    logical function test_closed_fit(iunit) result(success)
       integer, optional, intent(in) :: iunit

       real(FP_REAL), allocatable :: x(:,:),w(:),y(:,:),u(:)
       type(fitpack_closed_curve) :: curve
       integer :: ierr,loop,useUnit,i

       success = .true.

       if (present(iunit)) then
           useUnit = iunit
       else
           useUnit = output_unit
       end if

       allocate(x(2,19))

       x(1,1:18) = [-4.7,-7.048,-6.894,-3.75,-1.042,0.938,2.5,3.524,4.511,5.0,4.886,3.524,3.2,1.302,-1.424,&
                    -3.0,-3.064,-3.665]
       x(2,1:18) = [0.0,2.565,5.785,6.495,5.909,5.318,4.33,2.957,1.642,0.0,-1.779,-2.957,-5.543,-7.386,-8.075,&
                    -5.196,-2.571,-1.334]

       ! Set closed curve
       x(:,19) = x(:,1)

       ! Use flat weights, do not supply parameter values
       allocate(w(size(x,2)),source=one)

       ! Supply parameter values (also used as evaluation points)
       u = [(20*i,i=0,size(x,2)-1)]


       do loop=1,8

          select case (loop)

             ! start with a least-squares point (s is very large)
             case (1); ierr = curve%new_fit(x,w=w,smoothing=900.0_FP_REAL)

             ! Smaller values of s to get a tighter approximation
             case (2); ierr = curve%fit(smoothing=10.0_FP_REAL)
             case (3); ierr = curve%fit(smoothing=0.1_FP_REAL)

             ! Larger values to get a smoother approximation
             case (4); ierr = curve%fit(smoothing=0.5_FP_REAL)

             ! New fit to get possibly fewer knots
             case (5); ierr = curve%new_fit(x,w=w,smoothing=0.5_FP_REAL)

             ! Let the program determine parameter values u(i)
             case (6); ierr = curve%new_fit(x,w=w,smoothing=0.5_FP_REAL)

             ! Quintic spline approximation
             case (7); ierr = curve%new_fit(x,w=w,smoothing=0.5_FP_REAL,order=5)

             ! Interpolating curve
             case (8); ierr = curve%interpolate()

!                 case (9)
!
!                   ! finally we calculate a least-squares spline curve with specified knots
!                   iopt = -1
!                   n = 9+2*k
!                   j = k+2
!                   del = (u(m)-u(1))*0.125_FP_REAL
!                   do l=1,7
!                      al = l
!                      t(j) = u(1)+al*del
!                      j = j+1
!                   end do

          end select

          if (.not.FITPACK_SUCCESS(ierr)) then
              success = .false.
              write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
              exit
          end if

          ! Evaluate the spline curve
          y = curve%eval_many(u,ierr)

          if (.not.FITPACK_SUCCESS(ierr)) then
              success = .false.
              write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
              exit
          end if

       end do

       1000 format('[test_closed_fit] parametric curve test ',i0,' failed: ',a)

    end function test_closed_fit

    ! Test parametric curve
    logical function test_parametric_fit() result(success)

       real(FP_REAL), allocatable :: x(:,:),u(:),w(:),y(:,:)
       type(fitpack_parametric_curve) :: curve
       integer :: ierr,loop,useUnit

       success = .true.

       useUnit = output_unit

       ! Set data points
       u = [real(FP_REAL) :: 120,128,133,136,138,141,144,146,149,151,154,161,170,180,190,&
                           200,210,220,230,240,250,262,269,273,278,282,287,291,295,299,305,315]

       allocate(x(2,32))

       x(1,:) = [-1.5141,-2.0906,-1.9253,-0.8724,-0.3074,-0.5534,0.0192,1.2298,2.5479,2.4710,1.7063,&
                 1.1183,0.5534,0.4727,0.3574,0.1998,0.2882,0.2613,0.2652,0.2805,0.4112,0.9377,1.3527,&
                 1.5564,1.6141,1.6333,1.1567,0.8109,0.2498,-0.2306,-0.7571,-1.1222]
       x(2,:) = [0.5150,1.3412,2.6094,3.2358,2.7401,2.7823,3.5932,3.8353,2.5863,1.3105,0.6841,0.2575,&
                 0.2460,0.3689,0.2460,0.2998,0.3651,0.3343,0.3881,0.4573,0.5918,0.7110,0.4035,0.0769,&
                 -0.3920,-0.8570,-1.3412,-1.5641,-1.7409,-1.7178,-1.2989,-0.5572]

       ! Use flat weights
       allocate(w(size(x,2)),source=one)

       do loop=1,8

          select case (loop)

             ! start with a polynomial curve ( s very large)
             case (1); ierr = curve%new_fit(x,u=u,w=w,smoothing=100.0_FP_REAL)

             ! Smaller values of s to get a tighter approximation
             case (2); ierr = curve%fit(smoothing=1.0_FP_REAL)
             case (3); ierr = curve%fit(smoothing=0.05_FP_REAL)

             ! Larger values to get a smoother approximation
             case (4); ierr = curve%fit(smoothing=0.25_FP_REAL)

             ! New fit to get possibly fewer knots
             case (5); ierr = curve%new_fit(x,u=u,w=w,smoothing=0.25_FP_REAL)

             ! Let the program determine parameter values u(i)
             case (6); ierr = curve%new_fit(x,w=w,smoothing=0.25_FP_REAL)

             ! Quintic spline approximation
             case (7); ierr = curve%new_fit(x,w=w,smoothing=0.25_FP_REAL,order=5)

             ! Interpolating curve
             case (8); ierr = curve%interpolate()

!                 case (9)
!
!                    !  finally we calculate a least-squares spline curve with specified knots
!                    iopt =-1
!                    n = 9+2*k
!                    j = k+2
!                    del = (ue-ub)*0.125_FP_REAL
!                    do l=1,7
!                        al = l
!                        t(j) = ub+al*del
!                        j = j+1
!                    end do

          end select

          if (.not.FITPACK_SUCCESS(ierr)) then
              success = .false.
              write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
              exit
          end if

          ! Evaluate the spline curve
          y = curve%eval(u,ierr)

          if (.not.FITPACK_SUCCESS(ierr)) then
              success = .false.
              write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
              exit
          end if

       end do

       1000 format('[test_parametric_fit] parametric curve test ',i0,' failed: ',a)

    end function test_parametric_fit

    ! Dumb test: fit a sine function
    logical function test_sine_fit() result(success)

       integer, parameter     :: N = 200
       real(FP_REAL), parameter :: RTOL = 1.0e-1_FP_REAL
       real(FP_REAL), parameter :: ATOL = 1.0e-2_FP_REAL
       type(fitpack_curve) :: curve
       real(FP_REAL) :: x(N),y(N),xrand(N),yeval,yprime,dfdx(0:3),fint,eint
       integer :: ierr,i,order

       success = .false.

       ! Generate a sine function with 200 points
       x = linspace(zero,pi2,N)
       y = sin(x)

       ! Create INTERPOLATING
       ierr = curve%new_fit(x,y,smoothing=zero)

       ! Failed to create
       if (.not.FITPACK_SUCCESS(ierr)) then
          print *, '[sine_fit] error generating sine function '
          return
       end if

       ! Create 200 points in between the range
       xrand(1:N-1) = half*(x(1:N-1)+x(2:N))
       xrand(N)     = x(N)

       do i=1,n

          ! Evaluate curve
          yeval = curve%eval(xrand(i),ierr)
          if (.not.FITPACK_SUCCESS(ierr)) then
             print *, '[sine_fit] error evaluating sine function '
             return
          end if

          ! Get analytical function and derivatives
          dfdx(0) = sin(xrand(i)) ! the function
          dfdx(1) = cos(xrand(i))
          dfdx(2) = -dfdx(0)
          dfdx(3) = -dfdx(1)

          ! error
          if (.not.(abs(yeval-dfdx(0))*rewt(RTOL,ATOL,dfdx(0))<=one)) then
             print 1, xrand(i),yeval,dfdx(0)
             return
          end if

          ! Evaluate first derivative
          do order = 1,3
             yprime = curve%dfdx(xrand(i),order=order,ierr=ierr)

             ! Check evaluation
             if (.not.FITPACK_SUCCESS(ierr)) then
               print 2, order,xrand(i),FITPACK_MESSAGE(ierr)
               return
             end if

             ! Check error
             if (.not.(abs(yprime-dfdx(order))*rewt(RTOL,ATOL,dfdx(order))<=one)) then
                print 3, order,xrand(i),yprime,dfdx(order)
                return
             end if
          end do

       end do

       ! Evaluate integral, compare with exact
       fint = curve%integral(from=pi/3,to=two*pi)
       eint = cos(pi/3)-cos(two*pi)

       ! Check error
       if (.not.(abs(eint-fint)*rewt(RTOL,ATOL,eint)<=one)) then
          print 4, pi/3,two*pi,fint,eint
          success = .false.
          return
       end if

       ! All checks passed: success!
       success = .true.

       1 format('[sine_fit] sine function error is too large: x=',f6.2,' yspline=',f6.2,' analytical=',f6.2)
       2 format('[sine_fit] cannot evaluate ',i0,'-th derivative at ',f6.2,': ',a)
       3 format('[sine_fit] ',i0,'-th derivative error is too large: x=',f6.2,' yp(spline)=',f6.2,' analytical=',f6.2)
       4 format('[sine_fit] integral error is too large: [a=',f6.2,',b=',f6.2,'] int(spline)=',f6.2,' analytical=',f6.2)

    end function test_sine_fit

    ! Test zeros of a cubic spline
    logical function test_zeros() result(success)

       type(fitpack_curve) :: curve
       real(FP_REAL), allocatable :: x(:),y(:),x0(:)
       integer :: ierr

       success = .false.

       ! Try f(x) = x3 � 3x2 + 2x = x(x � 1)(x � 2), with real roots x = 0, x = 1, and x = 2.
       x = linspace(-10.0_FP_REAL,10.0_FP_REAL,20)
       y = x**3-3*x**2+2*x

       ! Get the interpolating curve
       ierr = curve%new_fit(x,y,smoothing=zero)

       ! Get the zeros
       x0 = curve%zeros(ierr)

       success = FITPACK_SUCCESS(ierr) .and. size(x0)==3 &
                 .and. all(abs(x0(1:3)-[zero,one,two])<sqrt(epsilon(zero)))

    end function test_zeros

    !> Zeros and Fourier integrals for each degree: only a cubic spline has the integrals, the others give an error
    logical function test_zeros_and_fourier_degrees() result(success)

        integer, parameter :: N = 41

        type(fitpack_curve)          :: curve
        type(fitpack_periodic_curve) :: periodic
        real(FP_REAL)    :: x(N)
        integer(FP_SIZE) :: degree

        success = .true.

        x = linspace(zero,one,N)

        do degree=1,5
           call check(curve,sin(7*x+0.3_FP_REAL),2,'curve')
           call check(periodic,sin(pi2*x+0.3_FP_REAL),2,'periodic curve')
        end do

        contains

            subroutine check(spline,y,nzeros,name)
                class(fitpack_curve), intent(inout) :: spline
                real(FP_REAL), intent(in) :: y(N)
                integer, intent(in) :: nzeros
                character(*), intent(in) :: name

                integer(FP_FLAG) :: ierr(3)
                real(FP_REAL)    :: sine(2),cosine(2)
                real(FP_REAL), allocatable :: roots(:)
                logical :: ok

                call spline%new_points(x,y)
                ierr(1) = spline%fit(smoothing=1.0e-3_FP_REAL,order=degree)
                roots   = spline%zeros(ierr(2))
                call spline%fourier_coefficients([zero,one],sine,cosine,ierr(3))

                ok = all(FITPACK_SUCCESS(ierr(1:2))) .and. spline%order==degree .and. size(roots)==nzeros
                ok = ok .and. all(abs(spline%eval(roots))<1.0e-14_FP_REAL)
                if (degree==3) then
                    ok = ok .and. FITPACK_SUCCESS(ierr(3))
                    ok = ok .and. abs(cosine(1)-spline%integral(zero,one))<1.0e-14_FP_REAL
                else
                    ok = ok .and. ierr(3)==FITPACK_INPUT_ERROR .and. all(ieee_is_nan([sine,cosine]))
                end if

                if (ok) return
                print *, '[test_zeros_and_fourier_degrees] ',name,', degree ',degree,': ierr=',ierr, &
                         ' zeros=',roots,' sine=',sine,' cosine=',cosine
                success = .false.

            end subroutine check

    end function test_zeros_and_fourier_degrees

    !> A spline of each degree interpolates a polynomial of that degree with known zeros
    logical function test_zeros_every_degree() result(success)

        integer, parameter :: N = 21
        real(FP_REAL), parameter :: ROOTS(5) = [0.52_FP_REAL,0.13_FP_REAL,0.91_FP_REAL,0.34_FP_REAL,0.77_FP_REAL]

        type(fitpack_curve) :: curve
        real(FP_REAL)       :: x(N),y(N)
        real(FP_REAL), allocatable :: x0(:)
        integer(FP_FLAG)    :: ierr(2)
        integer(FP_SIZE)    :: degree,i
        logical             :: ok

        success = .true.

        x = linspace(zero,one,N)

        do degree=1,5

            y = one
            do i=1,degree
                y = y*(x-ROOTS(i))
            end do

            ierr(1) = curve%new_fit(x,y,smoothing=zero,order=degree)
            x0      = curve%zeros(ierr(2))

            ok = all(FITPACK_SUCCESS(ierr)) .and. curve%order==degree .and. size(x0)==degree
            if (ok) ok = all(x0(1:degree-1)<x0(2:degree))
            do i=1,degree
                if (ok) ok = minval(abs(x0-ROOTS(i)))<1.0e-12_FP_REAL
            end do

            if (ok) cycle
            print *, '[test_zeros_every_degree] degree ',degree,': ierr=',ierr,' zeros=',x0
            success = .false.

        end do

    end function test_zeros_every_degree

    !> sprootk on the knots 0,1,2,3,4: zeros at a knot and at the ends, multiple zeros, intervals of zeros,
    !> no zero, too many zeros, invalid input
    logical function test_sprootk_special_zeros() result(success)

        integer(FP_SIZE), parameter :: MAXN = 18
        real(FP_REAL),    parameter :: none(0) = zero

        integer(FP_SIZE) :: i,j,k,n,nk1
        real(FP_REAL)    :: t(MAXN),c(MAXN),a,eps

        success = .true.
        eps     = epsilon(one)

        degrees: do k=1,5

            nk1 = k+4
            n   = nk1+k+1
            c   = zero
            t(1:k+1)     = zero
            t(k+2:k+4)   = [one,two,three]
            t(nk1+1:MAXN) = four

            ! zeros at the two ends and at the middle knot
            c(2:k+3) = [(real(sign(1,k+5-2*i),FP_REAL),i=2,k+3)]
            if (mod(k,2)==1) c((k+5)/2) = zero
            call check('knot and both ends',[zero,two,four],10*eps)
            call check('no space for the last zero',[zero,two],10*eps,flag=FITPACK_INSUFFICIENT_STORAGE)

            ! (x-a)**k
            c(1:nk1) = [(product(t(i+1:i+k)-1.3_FP_REAL),i=1,nk1)]
            call check('multiplicity k',[1.3_FP_REAL],three*(16*k*eps)**(one/k))

            ! rounding errors in the coefficients: a zero at a knot, and a double zero (x-a)**2 at many
            ! points, with the knots and the two ends
            if (k>1) then
                do j=0,40
                    a = 0.1_FP_REAL*j
                    c(1:nk1) = [(quadratic(t(i+1:i+k)-two,t(i+1:i+k)+a+one),i=1,nk1)]
                    call check('zero at a knot',[two],100*eps)
                    c(1:nk1) = [(quadratic(t(i+1:i+k)-a,t(i+1:i+k)-a),i=1,nk1)]
                    call check('double zero',[a],1.0e-6_FP_REAL)
                end do
            else
                c(1:nk1) = [one,one,zero,one,one]
                call check('double zero at a knot',[two],10*eps)
            end if

            ! the spline is zero on a knot interval (k+1 coefficients)
            do i=1,4
                c(1:nk1)  = one
                c(i:i+k)  = zero
                select case (i)
                   case (1);      call check('zero on the first interval',[one],10*eps)
                   case (4);      call check('zero on the last interval',[three],10*eps)
                   case default;  call check('zero on one interval',[(real(j,FP_REAL),j=i-1,i)],10*eps)
                end select
            end do
            c(1:nk1) = zero;              call check('zero everywhere',none,zero)

            ! no zero
            c(1:nk1) = one;               call check('positive',none,zero)
            c(1:nk1) = -tiny(one);        call check('negative and small',none,zero)

            ! invalid input
            c(1:nk1) = one
            c(2)     = ieee_value(one,ieee_quiet_nan)
            call check('NaN coefficient',none,zero,flag=FITPACK_INPUT_ERROR)
            c(2)     = one
            t(1:k+1) = -huge(one)/1.5_FP_REAL
            t(nk1+1:MAXN) = huge(one)/1.5_FP_REAL
            call check('range of the knots overflows',none,zero,flag=FITPACK_INPUT_ERROR)
            t(1:k+1) = zero
            t(nk1+1:MAXN) = ieee_value(one,ieee_positive_inf)
            call check('infinite last knots',none,zero,flag=FITPACK_INPUT_ERROR)
            t(nk1+1:MAXN) = four
            t(k+3)   = half
            call check('decreasing knots',none,zero,flag=FITPACK_INPUT_ERROR)
            n        = 2*k+1
            call check('too few knots',none,zero,flag=FITPACK_INSUFFICIENT_KNOTS)

            ! a jump from 1 to -1 at a knot of multiplicity k+1 is not a zero
            n = 3*(k+1)
            t(k+2:2*k+2) = two
            t(2*k+3:n)   = four
            c(1:k+1)     = one
            c(k+2:n)     = -one
            call check('jump',none,zero)

        end do degrees

        ! the degree is not between 1 and 5
        n = 14
        t(1:n) = [(real(i,FP_REAL),i=1,n)]
        c = one
        k = 0; call check('degree',none,zero,flag=FITPACK_INPUT_ERROR)
        k = 6; call check('degree',none,zero,flag=FITPACK_INPUT_ERROR)

        contains

            !> A B-spline coefficient of the polynomial (x-a)*(x-b), from its k knots minus a and minus b
            pure real(FP_REAL) function quadratic(ta,tb)
                real(FP_REAL), intent(in) :: ta(:),tb(:)
                quadratic = (sum(ta)*sum(tb)-sum(ta*tb))/(size(ta)*(size(ta)-1))
            end function quadratic

            subroutine check(name,expected,tolerance,flag)
                character(*),     intent(in) :: name
                real(FP_REAL),    intent(in) :: expected(:),tolerance
                integer(FP_FLAG), intent(in), optional :: flag

                real(FP_REAL)    :: z(MAXN)
                integer(FP_SIZE) :: m,mest
                integer(FP_FLAG) :: ier,ier0
                logical :: ok

                ier0 = FITPACK_OK
                if (present(flag)) ier0 = flag

                mest = merge(size(expected),MAXN,ier0==FITPACK_INSUFFICIENT_STORAGE)
                call sprootk(t,n,c,k,z,mest,m,ier)

                ok = ier==ier0 .and. m==size(expected)
                if (ok) ok = all(abs(z(1:m)-expected)<=tolerance)
                if (ok) return

                print *, '[test_sprootk_special_zeros] degree ',k,', ',name,': ier=',ier,' zeros=',z(1:m)
                success = .false.

            end subroutine check

    end function test_sprootk_special_zeros

    !> sprootk on splines with random coefficients: the zeros are zeros, the sign of the spline changes at
    !> each of them and nowhere else, and for degree 3 they are the zeros of sproot
    logical function test_sprootk_random_splines() result(success)

        integer(FP_SIZE), parameter :: INTERVALS = 8, MAXN = INTERVALS+11, GRID = 801, NSPLINES = 400

        integer(int64)   :: seed
        integer(FP_SIZE) :: i,trial,k,n,nk1,m,m3
        integer(FP_FLAG) :: ier,ier3
        real(FP_REAL)    :: t(MAXN),c(MAXN),z(MAXN),z3(MAXN),x(GRID+MAXN),s(GRID+MAXN),bound
        logical          :: ok

        success = .true.
        seed    = 12345_int64

        degrees: do k=1,5

            nk1 = INTERVALS+k
            n   = nk1+k+1

            splines: do trial=1,NSPLINES

                c = zero
                do i=1,nk1
                    seed = mod(16807_int64*seed,2147483647_int64)
                    c(i) = two*(real(seed,FP_REAL)/2147483647.0_FP_REAL)-one
                end do

                ! knots 0,1,...,8; in each second spline of degree 2 or more, 3 is a double knot instead of 4
                t(1:k)     = zero
                t(k+1:nk1) = [(real(i,FP_REAL),i=0,INTERVALS-1)]
                t(nk1+1:)  = INTERVALS
                if (k>1 .and. mod(trial,2)==0) t(k+5) = three

                call sprootk(t,n,c,k,z,MAXN,m,ier)

                ! an error of one unit in the last place of z is included
                bound = 32*k*epsilon(one)*maxval(abs(c(1:nk1)))

                ok = ier==FITPACK_OK
                if (ok .and. m>0) then
                    ok = z(1)>=zero .and. z(m)<=INTERVALS .and. all(z(1:m-1)<z(2:m))
                    call splev(t,n,c,k,z,s,m,OUTSIDE_EXTRAPOLATE,ier)
                    ok = ok .and. all(abs(s(1:m))<=bound)
                end if

                ! a grid, and one point between each two zeros
                if (ok) then
                    x(1:GRID) = linspace(zero,real(INTERVALS,FP_REAL),GRID)
                    i = GRID+max(m-1,0)
                    x(GRID+1:i) = half*(z(1:i-GRID)+z(2:i-GRID+1))
                    call splev(t,n,c,k,x,s,i,OUTSIDE_EXTRAPOLATE,ier)
                    ok = all(abs(s(1:i))<=bound .or. (s(1:i)*c(1)>zero .eqv. zeros_before(x(1:i))==0))
                end if

                if (ok .and. k==3) then
                    call sproot(t,n,c,z3,MAXN,m3,ier3)
                    ok = ier3==FITPACK_OK .and. m3==m
                    if (ok) ok = all(abs(z(1:m)-z3(1:m))<1.0e-10_FP_REAL)
                end if

                if (ok) cycle splines
                print *, '[test_sprootk_random_splines] degree ',k,', spline ',trial,': ier=',ier,' zeros=',z(1:m)
                success = .false.
                return

            end do splines

        end do degrees

        contains

            !> The number of zeros before a point, modulo 2
            elemental integer function zeros_before(point)
                real(FP_REAL), intent(in) :: point
                zeros_before = mod(count(z(1:m)<point),2)
            end function zeros_before

    end function test_sprootk_random_splines

    ! Periodic test: fit a cosine function
    logical function test_periodic_fit() result(success)

       integer, parameter     :: N = 200
       real(FP_REAL), parameter :: RTOL = 1.0e-2_FP_REAL
       real(FP_REAL), parameter :: ATOL = 1.0e-4_FP_REAL
       type(fitpack_periodic_curve) :: curve
       real(FP_REAL) :: x(N),y(N),xrand(N),yeval,yprime,dfdx(0:3),fint,eint
       integer :: ierr,i,order

       success = .false.

       ! Generate a periodic function with 200 points
       x = linspace(zero,pi2,N)
       y = fun(x)

       ! Create INTERPOLATING
       ierr = curve%new_fit(x,y,smoothing=zero)

       ! Failed to create
       if (.not.FITPACK_SUCCESS(ierr)) then
          print *, '[periodic_fit] error generating sine function '
          return
       end if

       ! Create 200 points in between the range. Include both extremes
       xrand(1)     = x(1)
       xrand(2:N-1) = half*(x(1:N-2)+x(2:N-1))
       xrand(N)     = x(n)

       do i=1,n

          ! Evaluate curve
          yeval = curve%eval(xrand(i),ierr);
          if (.not.FITPACK_SUCCESS(ierr)) then
             print *, '[periodic_fit] error evaluating sine function '
             return
          end if

          ! Get analytical function and derivatives
          dfdx(0) =  cos(xrand(i)) +   sin(2*xrand(i)) ! the function
          dfdx(1) = -sin(xrand(i)) + 2*cos(2*xrand(i)) ! derivative
          dfdx(2) = -cos(xrand(i)) - 4*sin(2*xrand(i))
          dfdx(3) = +sin(xrand(i)) - 8*cos(2*xrand(i))

          ! error
          if (.not.(abs(yeval-dfdx(0))*rewt(RTOL,ATOL,dfdx(0))<=one)) then
             print 1, xrand(i),yeval,dfdx(0)
             return
          end if

          ! Evaluate first derivative
          do order = 1,3
             yprime = curve%dfdx(xrand(i),order=order,ierr=ierr)

             ! Check evaluation
             if (.not.FITPACK_SUCCESS(ierr)) then
               print 2, order,xrand(i),FITPACK_MESSAGE(ierr)
               return
             end if

             ! Check error
             if (.not.(abs(yprime-dfdx(order))*rewt(RTOL,ATOL,dfdx(order))<=one)) then
                print 3, order,xrand(i),yprime,dfdx(order)
                return
             end if
          end do

       end do

       ! Test integral calculation *across the periodic boundary*
       fint = curve%integral(from=half*pi,to=3*pi)
       eint = intgl(3*pi)-intgl(half*pi)

       ! Check error
       if (.not.(abs(eint-fint)*rewt(RTOL,ATOL,eint)<=one)) then
          print 4, pi/3,two*pi,fint,eint
          return
       end if

       ! All checks passed: success!
       success = .true.

       1 format('[periodic_fit] sine function error is too large: x=',f6.2,' yspline=',f6.2,' analytical=',f6.2)
       2 format('[periodic_fit] cannot evaluate ',i0,'-th derivative at ',f6.2,': ',a)
       3 format('[periodic_fit] ',i0,'-th derivative error is too large: x=',f6.2,' yp(spline)=',f6.2,' analytical=',f6.2)
       4 format('[periodic_fit] integral error is too large: [a=',f6.2,',b=',f6.2,'] int(spline)=',f6.2,' analytical=',f6.2)

       contains

         elemental real(FP_REAL) function fun(x) result(y)
            real(FP_REAL), intent(in) :: x
            y = cos(x) + sin(2*x)
         end function fun

         elemental real(FP_REAL) function intgl(x) result(y)
            real(FP_REAL), intent(in) :: x
            y = sin(x) - half*cos(2*x)
         end function intgl

    end function test_periodic_fit

    ! Periodic test: fit the same data at every degree above the second one. percur asks for a
    ! larger working array than curfit, so a curve that sizes its workspace for curfit alone
    ! returns ier=10 from the third degree up.
    logical function test_periodic_degrees() result(success)

       ! Few enough points that the curfit working-array size falls short at every degree here
       integer, parameter       :: N = 25
       integer, parameter       :: MAX_DEGREE = 5   ! the highest degree fitpack fits a curve with
       real(FP_REAL), parameter :: RTOL = 1.0e-2_FP_REAL
       real(FP_REAL), parameter :: ATOL = 1.0e-4_FP_REAL
       type(fitpack_periodic_curve) :: curve
       real(FP_REAL) :: x(N),y(N),xmid(N-1),yeval,yexact
       integer(FP_SIZE) :: k
       integer :: ierr,i

       success = .false.

       ! A periodic function sampled over one whole period
       x = linspace(zero,pi2,N)
       y = fun(x)

       ! Probe in between the fitting points
       xmid = half*(x(1:N-1)+x(2:N))

       degrees: do k = 3,MAX_DEGREE

          ! Create INTERPOLATING
          ierr = curve%new_fit(x,y,smoothing=zero,order=k)

          if (.not.FITPACK_SUCCESS(ierr)) then
             print 1, k,FITPACK_MESSAGE(ierr)
             return
          end if

          do i = 1,N-1

             yeval = curve%eval(xmid(i),ierr)
             if (.not.FITPACK_SUCCESS(ierr)) then
                print 2, k,xmid(i),FITPACK_MESSAGE(ierr)
                return
             end if

             yexact = fun(xmid(i))
             if (.not.(abs(yeval-yexact)*rewt(RTOL,ATOL,yexact)<=one)) then
                print 3, k,xmid(i),yeval,yexact
                return
             end if

          end do

       end do degrees

       ! All checks passed: success!
       success = .true.

       1 format('[periodic_degrees] cannot fit a periodic curve of degree ',i0,': ',a)
       2 format('[periodic_degrees] cannot evaluate the degree-',i0,' curve at x=',f6.2,': ',a)
       3 format('[periodic_degrees] degree-',i0,' error is too large: x=',f6.2,' yspline=',f6.2,' analytical=',f6.2)

       contains

         elemental real(FP_REAL) function fun(x) result(y)
            real(FP_REAL), intent(in) :: x
            y = cos(x) + sin(2*x)
         end function fun

    end function test_periodic_degrees

    logical function test_polar_fit(iunit) result(success)
       integer, optional, intent(in) :: iunit

       type(fitpack_polar) :: polar
       integer :: m,useUnit,loop,ierr
       character(64) :: domain
       real(FP_REAL), allocatable :: x(:),y(:),z(:),w(:),f(:),exact(:)
       real(FP_REAL) :: avg,ermax

       ! Initialization.
       success = .true.
       if (present(iunit)) then
           useUnit = iunit
       else
           useUnit = output_unit
       end if

       ! Get datapoints from array "dapola"
       x = dapola(1:600-2:3)
       y = dapola(2:600-1:3)
       z = dapola(3:600  :3)

       ! And the exact function value
       exact = testpo(x,y)

       ! Number of points
       m = size(x)

       ! Set uniform weights: w(i)=(0.01)**(-1), where 0.01 is an estimate for the standard deviation
       ! of the error in z(i)).
       allocate(w(m),f(m),source=100.0_FP_REAL)

       ! we determine a number of smoothing spline approximations on the unit disk: x**2+y**2 <= 1.
       approximations: do loop=1,6

           ! Compute/update fit
           select case (loop)
              case (1)
                  domain = 'unity disk'
                  ierr = polar%new_fit(x,y,z,unit_disk,w,smoothing=1500.0_FP_REAL)
              case (2)
                  ierr = polar%fit(smoothing=200.0_FP_REAL)
              case (3)
                  ierr = polar%fit(smoothing=170.0_FP_REAL)
              case (4)
                  ! Ellipsoid: Only consider datapoints inside this domain
                  domain = ' ellipsoid'
                  x = x(1:90)
                  y = y(1:90)
                  z = z(1:90)
                  w = w(1:90)

                  ! Impose z=0 at the boundary by shifting all previous z's
                  z     = z - 0.4_FP_REAL
                  exact = testpo(x,y) - 0.4_FP_REAL
                  ierr  = polar%new_fit(x,y,z,rad2_ellipsoid,w,smoothing=90.0_FP_REAL)
              case (5)

                  ! Determine least-squares approximation with current knots
                  ierr = polar%least_squares()

              case (6)

                  ! Determine interpolating spline
                  ierr = polar%interpolate()

           end select

           if (.not.FITPACK_SUCCESS(ierr)) then
               success = .false.
               write(useUnit,1000) loop,trim(domain),FITPACK_MESSAGE(ierr)
               exit
           end if

           ! Evaluate fit at the initial points
           f = polar%eval(x,y,ierr)

           if (.not.FITPACK_SUCCESS(ierr)) then
               success = .false.
               write(useUnit,1000) loop,trim(domain),FITPACK_MESSAGE(ierr)
               exit
           end if

           ! Determine mean and maximum errors
           avg   = sum(abs(f-exact))/m
           ermax = maxval(abs(f-exact),1)

           write(useUnit,920) trim(domain),polar%smoothing,avg,ermax

       end do approximations

        920 format('[test_polar_fit] ',a,': s=',f7.1,', mean error = ',f7.4,5x,'max. error = ',f7.4)
       1000 format('[test_polar_fit] polar test ',i0,' (',a,' domain) failed: ',a)

       contains

          !  test function for the polar package
          elemental real(FP_REAL) function testpo(x,y)
              real(FP_REAL), intent(in) ::x,y
              testpo=(x**2+y**2)/((x+y)**2+half)
          end function testpo

          ! CIRCLE: the boundary of the approximation domain  x**2+y**2<=1. in polar coordinates
          pure real(FP_REAL) function unit_disk(v)
             real(FP_REAL), intent(in) :: v
             unit_disk = one
             return
          end function unit_disk

          ! ELLIPSOID: the boundary of the approximation domain  3*x**2+3*y**2-4*x*y<=1. in polar coordinates
          pure real(FP_REAL) function rad2_ellipsoid(v)
             real(FP_REAL), intent(in) :: v
             rad2_ellipsoid = one/sqrt(three-two*sin(2*v))
             return
          end function rad2_ellipsoid

    end function test_polar_fit

    ! Test polar fitting with various boundary shapes
    ! This specifically tests the abstract interface fitpack_polar_boundary
    logical function test_polar_boundary(iunit) result(success)
       integer, optional, intent(in) :: iunit

       type(fitpack_polar) :: polar
       integer :: useUnit, ierr, m
       real(FP_REAL), allocatable :: theta(:), r(:), x(:), y(:), z(:), w(:), f(:)
       real(FP_REAL) :: avg, ermax

       success = .true.
       useUnit = output_unit; if (present(iunit)) useUnit = iunit

       ! Generate test points inside a cardioid: r = 0.5*(1 + cos(theta))
       m = 100
       theta = linspace(zero, pi2, m)
       r     = 0.4_FP_REAL * (one + cos(theta)) * linspace(0.3_FP_REAL, one, m)
       x     = r * cos(theta)
       y     = r * sin(theta)
       z     = test_func(x, y)
       w     = [(one, ierr=1,m)]

       ! Test 1: Cardioid boundary
       ierr = polar%new_fit(x, y, z, cardioid, w, smoothing=0.1_FP_REAL)
       if (.not.FITPACK_SUCCESS(ierr)) then
           success = .false.
           write(useUnit, 1000) 'cardioid', FITPACK_MESSAGE(ierr)
       else
           f = polar%eval(x, y, ierr)
           if (FITPACK_SUCCESS(ierr)) then
               avg   = sum(abs(f - z)) / m
               ermax = maxval(abs(f - z))
               write(useUnit, 920) 'cardioid', polar%smoothing, avg, ermax
           end if
       end if

       ! Generate test points inside a 3-petal rose: r = |cos(3*theta)|
       theta = linspace(zero, pi, m)
       r     = abs(cos(three * theta)) * linspace(0.3_FP_REAL, 0.9_FP_REAL, m)
       x     = r * cos(theta)
       y     = r * sin(theta)
       z     = test_func(x, y)

       ! Test 2: Rose curve boundary (use higher smoothing to avoid too many knots)
       ierr = polar%new_fit(x, y, z, rose_3petal, w, smoothing=1.0_FP_REAL)
       if (.not.FITPACK_SUCCESS(ierr)) then
           success = .false.
           write(useUnit, 1000) 'rose', FITPACK_MESSAGE(ierr)
       else
           f = polar%eval(x, y, ierr)
           if (FITPACK_SUCCESS(ierr)) then
               avg   = sum(abs(f - z)) / m
               ermax = maxval(abs(f - z))
               write(useUnit, 920) 'rose', polar%smoothing, avg, ermax
           end if
       end if

        920 format('[test_polar_boundary] ',a,': s=',f7.3,', mean error = ',f7.4,5x,'max. error = ',f7.4)
       1000 format('[test_polar_boundary] ',a,' domain failed: ',a)

    contains

       ! Test function
       elemental real(FP_REAL) function test_func(x, y)
           real(FP_REAL), intent(in) :: x, y
           test_func = sin(pi * x) * cos(pi * y)
       end function test_func

       ! Cardioid: r = 0.5*(1 + cos(theta))
       pure real(FP_REAL) function cardioid(theta)
           real(FP_REAL), intent(in) :: theta
           cardioid = half * (one + cos(theta))
       end function cardioid

       ! 3-petal rose: r = |cos(3*theta)|
       pure real(FP_REAL) function rose_3petal(theta)
           real(FP_REAL), intent(in) :: theta
           rose_3petal = max(abs(cos(three * theta)), 0.1_FP_REAL)
       end function rose_3petal

    end function test_polar_boundary

    logical function test_sphere_fit(iunit) result(success)
       integer, optional, intent(in) :: iunit

       type(fitpack_sphere) :: sphere
       integer :: useUnit,loop,ierr,i,j,m
       real(FP_REAL), allocatable, dimension(:) :: theta,phi,r,w,teval,phieval
       real(FP_REAL), allocatable, dimension(:,:) :: exact,f
       real(FP_REAL) :: avg,ermax
       character(64) :: loop_name

       ! Initialization.
       success = .true.
       if (present(iunit)) then
           useUnit = iunit
       else
           useUnit = output_unit
       end if

       ! Get latitude and longitude coordinates from array "dasphe"
       theta = min(deg2rad*dasphe(1:384-1:2),pi)
       phi   = min(deg2rad*dasphe(2:384  :2),pi2)
       r     = testsp(theta,phi) ! calculate the function values.

       ! Set up an evaluation grid at fixed observation points
       teval   = [((pi/32)*i,i=0,32)]
       phieval = [((pi2/32)*i,i=0,32)]
       allocate(exact(33,33)); forall(i=1:33,j=1:33) exact(j,i) = testsp(theta(i),phi(j))

       call write_grid_to_file('exact_grid',teval,phieval,exact)

       ! Number of points
       m = size(theta)

       ! Set uniform weights: w(i)=(0.01)**(-1), where 0.01 is an estimate for the standard deviation
       ! of the error in z(i)).
       allocate(w(m),source=1.0_FP_REAL)

       ! we determine a number of smoothing spline approximations on the unit disk: x**2+y**2 <= 1.
       approximations: do loop=1,3

           ! Compute/update fit
           select case (loop)
              case (1)
                ierr = sphere%new_fit(theta,phi,r,smoothing=500.0_FP_REAL)
              case (2)
                ierr = sphere%fit(smoothing=135.0_FP_REAL)
              case (3)
                ierr = sphere%fit(smoothing=15.0_FP_REAL)
           end select

           if (.not.FITPACK_SUCCESS(ierr)) then
               success = .false.
               write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
               exit
           end if

           ! Evaluate fit at the initial points
           f = sphere%eval(teval,phieval,ierr)

           write(loop_name,10) loop
           call write_grid_to_file(trim(loop_name),teval,phieval,f)

           if (.not.FITPACK_SUCCESS(ierr)) then
               success = .false.
               write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
               exit
           end if

           ! Determine mean and maximum errors
           avg   = sum(abs(f-exact))/size(f)
           ermax = maxval(abs(f-exact))

           !write(useUnit,920) sphere%smoothing,avg,ermax

       end do approximations

         10 format('loop_',i0)
        920 format('[test_polar_fit] s=',f7.1,', mean error = ',f7.4,5x,'max. error = ',f7.4)
       1000 format('[test_polar_fit] polar test ',i0,' failed: ',a)

       contains

          ! Write sphere data to file
          subroutine write_grid_to_file(fileName,theta,phi,data)
              character(*), intent(in) :: fileName
              real(FP_REAL), intent(in) :: theta(:),phi(:),data(:,:) ! [size(phi),size(theta)]

              integer :: iunit,i,j

              open(newunit=iunit,file=fileName,form='formatted',action='write')

              write(iunit,1) zero,theta

              do i=1,size(phi)
                 write(iunit,1) phi(i),(data(i,j),j=1,size(data,2))
              end do

              close(iunit)

              1 format(*(1pe13.5e3))

          end subroutine write_grid_to_file

          ! calculate the value of a test function for the sphere package.
          elemental real(FP_REAL) function testsp(v,u)
              real(FP_REAL), intent(in) :: u,v
              real(FP_REAL) :: cu,cv,rad1,rad2,rad3,su,sv
              cu = cos(u)
              cv = cos(v)
              su = sin(u)
              sv = sin(v)
              rad1 = (cu*sv*0.2_FP_REAL)**2+(su*sv)**2+(cv*0.5_FP_REAL)**2
              rad2 = (cu*sv)**2+(su*sv*0.5_FP_REAL)**2+(cv*0.2_FP_REAL)**2
              rad3 = (cu*sv*0.5_FP_REAL)**2+(su*sv*0.2_FP_REAL)**2+cv**2
              testsp = one/sqrt(rad1) + one/sqrt(rad2) + one/sqrt(rad3)
              return
          end function testsp

    end function test_sphere_fit

    !> Test surface fit from gridded data
    logical function test_gridded_fit(iunit) result(success)
        integer, optional, intent(in) :: iunit
        type(fitpack_grid_surface) :: surf

        integer :: ierr,loop,useUnit
        real(FP_REAL), allocatable :: fit_z(:,:)
        real(FP_REAL), parameter :: RTOL = 1.0e-4_FP_REAL
        real(FP_REAL), parameter :: ATOL = 1.0e-4_FP_REAL

        success = .true.
        if (present(iunit)) then
            useUnit = iunit
        else
            useUnit = output_unit
        end if

        !> Use tabulated data
        do loop = 1,5

            select case (loop)
               case (1)
                  ! we start computing the least-squares bicubic polynomial
                  ierr = surf%new_fit(daregr_x,daregr_y,daregr_z,smoothing=10.0_FP_REAL)
               case (2)
                  ierr = surf%fit(smoothing=0.22_FP_REAL)
               case (3)
                  ! Overfitting (s is too small
                  ierr = surf%fit(smoothing=0.1_FP_REAL)
               case (4)
                  ! Interpolating spline
                  ierr = surf%interpolate()
               case (5)
                  ! Quintic spline
                  ierr = surf%fit(smoothing=0.2_FP_REAL,order=5)
               case (6)
                  ! Finally, calculate a least-squares spline approximation with specified knots
!                  iopt = -1
!                  kx = 3
!                  ky = 3
!                  nx = 11
!                  ny = 11
!                  j  = kx+2
!
!                  tx(kx+2:kx+4) = [(half*(i-2),i=1,3)]
!                  ty(kx+2:kx+4) = tx(kx+2:kx+4)

            end select

            if (.not.FITPACK_SUCCESS(ierr)) then
                success = .false.
                write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
                exit
            end if

            ! Evaluation of the spline approximation on grid
            fit_z = surf%eval_ongrid(daregr_x,daregr_y,ierr)

            if (.not.FITPACK_SUCCESS(ierr)) then
                success = .false.
                write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
                exit
            end if

            if (loop==4) then
                ! Check that the evaluations match the original data
                success = all(abs(daregr_z-fit_z)*rewt(RTOL,ATOL,daregr_z)<one)
                if (.not.success) then
                    write(useUnit,1100) loop
                    print 900, 'daregr=',daregr_z
                    print 900, 'fit   =',fit_z
                    exit
                end if
            endif

        end do
        
         900 format(a,*(1x,1pe12.3))
        1000 format('[test_gridded_surface] test ',i0,' failed: ',a)
        1100 format('[test_gridded_surface] test ',i0,' evaluation failed ')


    end function test_gridded_fit


    !> Test surface fit from gridded data
    logical function test_gridded_polar(iunit) result(success)
        integer, optional, intent(in) :: iunit
        type(fitpack_grid_polar) :: polr

        integer :: ierr,loop,useUnit,i
        real(FP_REAL) :: z0,r
        real(FP_REAL), allocatable :: u(:),v(:),z(:,:),fit_z(:,:),exact_z(:,:),err(:,:)

        success = .true.
        if (present(iunit)) then
            useUnit = iunit
        else
            useUnit = output_unit
        end if

        !> Setup grid
        u = linspace(0.1_FP_REAL,0.9_FP_REAL,9)      ! u in [0,r]
        v = linspace(-pi,0.9_FP_REAL*pi,19)  ! v in [-pi,pi]
        r = one

        !> Get tabulated data from external datafile
        z  = reshape(dapogr(1:9*19),[19,9])
        z0 = dapogr(9*19+1)

        !> Get analytical solution on the grid points
        exact_z = polar_fun(spread(u,1,19),spread(v,2,9))

        !> Use tabulated data
        do loop = 1,6

            select case (loop)
               case (1)
                  ! Initialize domain
                  call polr%new_points(u,v,r,z)
                  call polr%write('polar_grid.dat')

                  ! Set c0-continuity at the origin
                  call polr%set_origin_BC(z0,exact=.false.,differentiable=.false.)
                  ! Non-vanishing at the boundary
                  polr%bc_boundary = OUTSIDE_EXTRAPOLATE

                  ! Large value of s for computing least-squares polynomial
                  ierr = polr%fit(smoothing=5.0_FP_REAL)
               case (2)
                  ierr = polr%fit(smoothing=0.1_FP_REAL)
               case (3)
                  ierr = polr%interpolate()
               case (4)

                  ! Change BCs
                  polr%bc_boundary = OUTSIDE_ZERO
                  call polr%set_origin_BC(polar_fun(zero,zero),exact=.true.,differentiable=.true.)
                  ierr = polr%fit(smoothing=0.1_FP_REAL)

               case (5)

                  call polr%set_origin_BC(differentiable=.true.)

                  ierr = polr%fit(smoothing=0.1_FP_REAL)

               case (6)

                  ierr = polr%least_squares()

            end select

            if (.not.FITPACK_SUCCESS(ierr)) then
                success = .false.
                write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
                exit
            end if

            ! Evaluation of the spline approximation
            fit_z = polr%eval(u,v,ierr)

            if (.not.FITPACK_SUCCESS(ierr)) then
                success = .false.
                write(useUnit,1100) loop,FITPACK_MESSAGE(ierr)
                exit
            end if

            ! Check error vs analytical solution
            err = abs(exact_z-fit_z)
            write(useUnit,800) polr%c(1),abs(polr%c(1)-polar_fun(zero,zero))
            write(useUnit,935) sum(err)/size(err),maxval(err)

        end do

         800 format('[test_gridded_polar] spline value at (0,0) = ',f7.3,5x,'error = ',f7.3)

         935 format('[test_gridded_polar] error: mean = ',f9.3,'     max. abs. = ',f9.3)

        1000 format('[test_gridded_polar] test ',i0,' failed: ',a)
        1100 format('[test_gridded_polar] test ',i0,' evaluation failed ')

        contains

        ! function program tespog calculates the value of the test function underlying the data.
        elemental real(FP_REAL) function polar_fun(u,v)
           real(FP_REAL), intent(in) :: u,v
           real(FP_REAL) :: x,y,f
           x = u*cos(v)
           y = u*sin(v)
           f = one-((3*x-one)**2+(3*y-one)**2)/(11.-6*(x+y))
           polar_fun = f-(one-x**2-y**2)*(x+y)*54.0_FP_REAL/121.0_FP_REAL
        end function polar_fun

    end function test_gridded_polar

    !> Test surface fit from gridded sphere data
    logical function test_gridded_sphere(iunit) result(success)
        integer, optional, intent(in) :: iunit
        type(fitpack_grid_sphere) :: spgr

        integer :: ierr,loop,useUnit
        real(FP_REAL), allocatable :: u(:),v(:),z(:,:),fit_z(:,:),exact_z(:,:),err(:,:)

        success = .true.
        if (present(iunit)) then
            useUnit = iunit
        else
            useUnit = output_unit
        end if

        !> Load grid and data
        u = daspgr_u
        v = daspgr_v
        z = reshape(daspgr_r,[size(v),size(u)])

        !> Get analytical solution on the grid points
        exact_z = tesspg(spread(u,1,size(v)),spread(v,2,size(u)))

        ! Check error of input data vs analytical solution
        err = abs(z-exact_z)
        write(useUnit,935) sum(err)/size(err),maxval(err)

        !> Use tabulated data
        do loop = 1,6

            select case (loop)
               case (1)

                  ! Initialize data
                  call spgr%new_points(u,v,z)

                  ! Set c0-continuity at the poles, no data values
                  call spgr%BC_south_pole(differentiable=.false.)
                  call spgr%BC_north_pole(differentiable=.false.)

                  ! A large value for s for computing the least-squares polynomial
                  ierr = spgr%fit(smoothing=60.0_FP_REAL)

               case (2)

                  ierr = spgr%fit(smoothing=0.05_FP_REAL)
               case (3)
                  ierr = spgr%interpolate()
               case (4)

                  ! a second set of approximations with c1-continuity at the poles and the exact values
                  call spgr%BC_north_pole(z0=tesspg(zero,zero),exact=.true.,differentiable=.true.,zero_grad=.false.)
                  call spgr%BC_south_pole(z0=tesspg(pi,zero),exact=.true.,differentiable=.true.,zero_grad=.false.)
                  ierr = spgr%fit(smoothing=0.05_FP_REAL)

               case (5)

                  ! Vanishing derivatives at the poles
                  call spgr%BC_north_pole(z0=tesspg(zero,zero),exact=.true.,differentiable=.true.,zero_grad=.true.)
                  call spgr%BC_south_pole(z0=tesspg(pi,zero),exact=.true.,differentiable=.true.,zero_grad=.true.)
                  ierr = spgr%fit(smoothing=0.05_FP_REAL)

               case (6)

                  ! finally we calculate the least-squares spline according to the current set of knots
                  ierr = spgr%least_squares()

            end select

            if (.not.FITPACK_SUCCESS(ierr)) then
                success = .false.
                write(useUnit,1000) loop,FITPACK_MESSAGE(ierr)
                exit
            end if

            ! Evaluation of the spline approximation
            fit_z = spgr%eval(u,v,ierr)

            if (.not.FITPACK_SUCCESS(ierr)) then
                success = .false.
                write(useUnit,1100) loop,FITPACK_MESSAGE(ierr)
                exit
            end if

            ! Check error vs analytical solution
            err = abs(exact_z-fit_z)
            write(useUnit,800) spgr%c(1),spgr%c(size(spgr%c))
            write(useUnit,800) tesspg(zero,zero),tesspg(pi,zero)
            write(useUnit,935) sum(err)/size(err),maxval(err)

        end do

         800 format('[test_gridded_sphere] spline value at the poles =',2(1x,f7.3,5x))

         935 format('[test_gridded_sphere] error: mean = ',f9.3,'     max. abs. = ',f9.3)

        1000 format('[test_gridded_sphere] test ',i0,' failed: ',a)
        1100 format('[test_gridded_sphere] test ',i0,' evaluation failed ')

        contains

          ! function program tesspg calculates the value of the test function
          ! underlying the data.
          elemental real(FP_REAL) function tesspg(u,v)
              real(FP_REAL), intent(in) :: u,v
              tesspg = 2.0_FP_REAL/(4.1_FP_REAL+cos(3*u)+3*cos(v+v+u*0.25_FP_REAL)*sin(u)**2)
              return
          end function tesspg

    end function test_gridded_sphere

    logical function test_parametric_surface(iunit) result(success)
        integer, optional, intent(in) :: iunit

        integer, parameter :: mu   = 21
        integer, parameter :: mv   = 11
        integer, parameter :: idim = 3
        integer :: useUnit,i,loop,ier
        type(fitpack_parametric_surface) :: surf
        real(FP_REAL), allocatable :: u(:),v(:),f1(:,:,:),f(:,:,:)


        success = .true.
        if (present(iunit)) then
            useUnit = iunit
        else
            useUnit = output_unit
        end if

        !  we generate the u-coordinates of the grid and load surface data
        u = [(i-1,i=1,mu)]
        v = [(u(2*i-1),i=1,mv)]

        ! dapasu is provided as [v,idim,u], f is requested as [v,u,idim] -> swap dimensions
        f  = reshape(dapasu,[mv,mu,idim],order=[1,3,2])

        !  main loop for the different spline approximations
        approximations: do loop=1,4
           select case (loop)
              case (1)

                 ! Smoothing surface, no periodicity constraint
                 ier = surf%new_fit(u,v,f,smoothing=0.07_FP_REAL,periodic_BC=[.false.,.false.])

              case (2)

                 ! A smoothign surface periodic in the v-variable
                 ier = surf%fit(periodic=[.false.,.true.])

              case (3)

                 ! Smoothing surface with both periodic variables
                 ier = surf%fit(periodic=[.true.,.true.])

              case (4)

                 ! Least-squares with specified knots
                 ier = surf%least_squares(u_knots=[(5.0_FP_REAL*i,i=1,3)],&
                                          v_knots=[(5.0_FP_REAL*i,i=1,3)])

           end select

           if (.not.FITPACK_SUCCESS(ier)) then
               success = .false.
               write(useUnit,1000) loop,FITPACK_MESSAGE(ier)
           end if

           !  printing of the fitting results.
           if (surf%iopt>=0) then
               write(useUnit,940) merge(1,0,surf%periodic_dim)
               write(useUnit,945) surf%smoothing
           else
               write(useUnit,935) merge(1,0,surf%periodic_dim)
           endif

           ! Evaluate the spline surface at the same nodes
           f1 = surf%eval(u,v,ier)

           if (.not.FITPACK_SUCCESS(ier)) then
               success = .false.
               write(useUnit,1000) loop,FITPACK_MESSAGE(ier)
               exit
           end if

        end do approximations

        935  format('0least-squares surface of periodicity',2i3)
        940  format('0smoothing surface of periodicity',2i3)
        945  format(' smoothing factor s=',f8.2)
       1000  format('[test_parametric_surface] case ',i0,' failed with message: ',a)

    end function test_parametric_surface

    !> Test that pack/expand round-trip preserves curve data
    logical function test_curve_comm_roundtrip() result(success)

        integer, parameter :: N = 50
        type(fitpack_curve) :: curve1, curve2
        real(FP_REAL) :: x(N), y(N), xtest(10), y1(10), y2(10)
        real(FP_COMM), allocatable :: buffer(:)
        integer(FP_SIZE) :: buf_size
        integer :: ierr, i

        success = .false.

        ! Generate test data: a simple polynomial
        x = linspace(zero, pi2, N)
        y = sin(x) + half * cos(2 * x)

        ! Create an interpolating curve
        ierr = curve1%new_fit(x, y, smoothing=zero)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_curve_comm_roundtrip] error creating curve: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Get buffer size and allocate
        buf_size = curve1%comm_size()
        allocate(buffer(buf_size))

        ! Pack curve into buffer
        call curve1%comm_pack(buffer)

        ! Expand buffer into new curve
        call curve2%comm_expand(buffer)

        ! Generate test points (different from fitting points)
        xtest = linspace(0.1_FP_REAL, pi2 - 0.1_FP_REAL, 10)

        ! Evaluate both curves
        y1 = curve1%eval(xtest)
        y2 = curve2%eval(xtest)

        ! Check that evaluations match
        if (maxval(abs(y1 - y2)) > epsilon(one)) then
            print *, '[test_curve_comm_roundtrip] evaluation mismatch after round-trip'
            print *, '  max difference: ', maxval(abs(y1 - y2))
            return
        end if

        ! Check scalar members
        if (curve1%m /= curve2%m) then
            print *, '[test_curve_comm_roundtrip] m mismatch: ', curve1%m, ' vs ', curve2%m
            return
        end if
        if (curve1%order /= curve2%order) then
            print *, '[test_curve_comm_roundtrip] order mismatch'
            return
        end if
        if (curve1%knots /= curve2%knots) then
            print *, '[test_curve_comm_roundtrip] knots mismatch'
            return
        end if
        if (abs(curve1%smoothing - curve2%smoothing) > epsilon(one)) then
            print *, '[test_curve_comm_roundtrip] smoothing mismatch'
            return
        end if
        if (abs(curve1%fp - curve2%fp) > epsilon(one)) then
            print *, '[test_curve_comm_roundtrip] fp mismatch'
            return
        end if

        ! Check array sizes match
        if (size(curve1%t) /= size(curve2%t)) then
            print *, '[test_curve_comm_roundtrip] t array size mismatch'
            return
        end if
        if (size(curve1%c) /= size(curve2%c)) then
            print *, '[test_curve_comm_roundtrip] c array size mismatch'
            return
        end if

        ! Check knot and coefficient values
        if (maxval(abs(curve1%t - curve2%t)) > epsilon(one)) then
            print *, '[test_curve_comm_roundtrip] t values mismatch'
            return
        end if
        if (maxval(abs(curve1%c - curve2%c)) > epsilon(one)) then
            print *, '[test_curve_comm_roundtrip] c values mismatch'
            return
        end if

        success = .true.

    end function test_curve_comm_roundtrip

    !> Test pack/expand round-trip for all fitter types.
    !> Uses the double-roundtrip pattern: pack obj1 -> expand into obj2 -> pack obj2 -> compare buffers.
    logical function test_comm_roundtrips() result(success)

        character(*), parameter :: PREFIX = '[test_comm_roundtrips] '
        integer(FP_FLAG) :: ierr
        integer :: i, j

        success = .true.

        ! --- fitpack_surface (scattered) ---
        scattered_surface: block
            integer, parameter :: NX = 5, NY = 5, NS = NX*NY
            type(fitpack_surface) :: s1, s2
            real(FP_REAL) :: xs(NS), ys(NS), zs(NS), xg(NX), yg(NY)

            xg = linspace(-one, one, NX)
            yg = linspace(-one, one, NY)
            call meshgrid(xg, yg, xs, ys)
            zs = xs**2 + ys**2

            ierr = s1%new_fit(xs, ys, zs)
            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, PREFIX//'surface fit failed: ', FITPACK_MESSAGE(ierr)
                success = .false.; return
            end if

            if (.not.check_roundtrip(s1, s2, 'fitpack_surface')) then
                success = .false.; return
            end if
        end block scattered_surface

        ! --- fitpack_grid_surface ---
        grid_surface: block
            type(fitpack_grid_surface) :: g1, g2

            ierr = g1%new_fit(daregr_x, daregr_y, daregr_z, smoothing=0.5_FP_REAL)
            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, PREFIX//'grid surface fit failed: ', FITPACK_MESSAGE(ierr)
                success = .false.; return
            end if

            if (.not.check_roundtrip(g1, g2, 'fitpack_grid_surface')) then
                success = .false.; return
            end if
        end block grid_surface

        ! --- fitpack_polar (scattered) ---
        scattered_polar: block
            type(fitpack_polar) :: p1, p2
            real(FP_REAL), allocatable :: x(:), y(:), z(:), w(:)

            x = dapola(1:600-2:3)
            y = dapola(2:600-1:3)
            z = dapola(3:600  :3)
            allocate(w(size(x)), source=100.0_FP_REAL)

            ierr = p1%new_fit(x, y, z, unit_disk_boundary, w)
            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, PREFIX//'polar fit failed: ', FITPACK_MESSAGE(ierr)
                success = .false.; return
            end if

            if (.not.check_roundtrip(p1, p2, 'fitpack_polar')) then
                success = .false.; return
            end if
        end block scattered_polar

        ! --- fitpack_grid_polar ---
        gridded_polar: block
            type(fitpack_grid_polar) :: p1, p2
            real(FP_REAL), allocatable :: u(:), v(:), z(:,:)
            real(FP_REAL) :: z0, r

            u = linspace(0.1_FP_REAL, 0.9_FP_REAL, 9)
            v = linspace(-pi, 0.9_FP_REAL*pi, 19)
            r = one
            z  = reshape(dapogr(1:9*19), [19,9])
            z0 = dapogr(9*19+1)

            call p1%new_points(u, v, r, z, z0)
            ierr = p1%fit(smoothing=0.05_FP_REAL)
            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, PREFIX//'grid polar fit failed: ', FITPACK_MESSAGE(ierr)
                success = .false.; return
            end if

            if (.not.check_roundtrip(p1, p2, 'fitpack_grid_polar')) then
                success = .false.; return
            end if
        end block gridded_polar

        ! --- fitpack_sphere (scattered) ---
        scattered_sphere: block
            type(fitpack_sphere) :: s1, s2
            real(FP_REAL), allocatable :: theta(:), phi(:), r(:)

            theta = min(deg2rad*dasphe(1:384-1:2), pi)
            phi   = min(deg2rad*dasphe(2:384  :2), pi2)
            r     = theta + phi ! simple function of coordinates

            ierr = s1%new_fit(theta, phi, r)
            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, PREFIX//'sphere fit failed: ', FITPACK_MESSAGE(ierr)
                success = .false.; return
            end if

            if (.not.check_roundtrip(s1, s2, 'fitpack_sphere')) then
                success = .false.; return
            end if
        end block scattered_sphere

        ! --- fitpack_grid_sphere ---
        gridded_sphere: block
            type(fitpack_grid_sphere) :: s1, s2
            real(FP_REAL), allocatable :: z(:,:)

            z = reshape(daspgr_r, [size(daspgr_v), size(daspgr_u)])

            ierr = s1%new_fit(daspgr_u, daspgr_v, z, smoothing=0.05_FP_REAL)
            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, PREFIX//'grid sphere fit failed: ', FITPACK_MESSAGE(ierr)
                success = .false.; return
            end if

            if (.not.check_roundtrip(s1, s2, 'fitpack_grid_sphere')) then
                success = .false.; return
            end if
        end block gridded_sphere

        ! --- fitpack_parametric_curve ---
        parametric_curve: block
            type(fitpack_parametric_curve) :: c1, c2
            real(FP_REAL), allocatable :: x(:,:), w(:), u(:)

            u = [real(FP_REAL) :: 120,128,133,136,138,141,144,146,149,151,154,161,170,180,190,&
                                200,210,220,230,240,250,262,269,273,278,282,287,291,295,299,305,315]
            allocate(x(2,32))
            x(1,:) = [-1.5141,-2.0906,-1.9253,-0.8724,-0.3074,-0.5534,0.0192,1.2298,2.5479,2.4710,1.7063,&
                       1.1183,0.5534,0.4727,0.3574,0.1998,0.2882,0.2613,0.2652,0.2805,0.4112,0.9377,1.3527,&
                       1.5564,1.6141,1.6333,1.1567,0.8109,0.2498,-0.2306,-0.7571,-1.1222]
            x(2,:) = [0.5150,1.3412,2.6094,3.2358,2.7401,2.7823,3.5932,3.8353,2.5863,1.3105,0.6841,0.2575,&
                       0.2460,0.3689,0.2460,0.2998,0.3651,0.3343,0.3881,0.4573,0.5918,0.7110,0.4035,0.0769,&
                      -0.3920,-0.8570,-1.3412,-1.5641,-1.7409,-1.7178,-1.2989,-0.5572]
            allocate(w(32), source=one)

            ierr = c1%new_fit(x, w=w, u=u, smoothing=0.2_FP_REAL)
            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, PREFIX//'parametric curve fit failed: ', FITPACK_MESSAGE(ierr)
                success = .false.; return
            end if

            if (.not.check_roundtrip(c1, c2, 'fitpack_parametric_curve')) then
                success = .false.; return
            end if
        end block parametric_curve

        ! --- fitpack_closed_curve ---
        closed_curve: block
            type(fitpack_closed_curve) :: c1, c2
            real(FP_REAL) :: x(2,19), w(19), u(19)

            x(1,1:18) = [-4.7,-7.048,-6.894,-3.75,-1.042,0.938,2.5,3.524,4.511,5.0,4.886,3.524,3.2,&
                          1.302,-1.424,-3.0,-3.064,-3.665]
            x(2,1:18) = [0.0,2.565,5.785,6.495,5.909,5.318,4.33,2.957,1.642,0.0,-1.779,-2.957,-5.543,&
                         -7.386,-8.075,-5.196,-2.571,-1.334]
            x(:,19) = x(:,1)
            w = one
            u = [(20*i, i=0,18)]

            ierr = c1%new_fit(x, w=w, u=u, smoothing=100.0_FP_REAL)
            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, PREFIX//'closed curve fit failed: ', FITPACK_MESSAGE(ierr)
                success = .false.; return
            end if

            if (.not.check_roundtrip(c1, c2, 'fitpack_closed_curve')) then
                success = .false.; return
            end if
        end block closed_curve

        ! --- fitpack_constrained_curve ---
        constrained_curve: block
            type(fitpack_constrained_curve) :: c1, c2
            real(FP_REAL) :: x(2,31)
            real(FP_REAL), allocatable :: w(:)

            x(1,:) = [-3.109,-2.188,-1.351,-0.605,0.093,0.451,0.652,0.701,0.518,0.277,0.008,-0.291,&
                      -0.562,-0.679,-0.637,-0.425,-0.049,0.575,1.334,2.167,3.206,4.099,4.872,5.710,&
                       6.330,6.741,6.928,6.965,6.842,6.593,6.269]
            x(2,:) = [3.040,2.876,2.634,2.183,1.586,1.010,0.382,-0.218,-0.632,-0.879,-0.981,-0.886,&
                      -0.642,-0.195,0.373,1.070,1.607,2.165,2.618,2.905,2.991,2.897,2.615,2.164,&
                       1.617,0.977,0.383,-0.194,-0.665,-0.901,-1.010]
            allocate(w(31), source=one)

            ierr = c1%new_fit(x, w=w, smoothing=60.0_FP_REAL)
            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, PREFIX//'constrained curve fit failed: ', FITPACK_MESSAGE(ierr)
                success = .false.; return
            end if

            if (.not.check_roundtrip(c1, c2, 'fitpack_constrained_curve')) then
                success = .false.; return
            end if
        end block constrained_curve

        ! --- fitpack_parametric_surface ---
        parametric_surface: block
            integer, parameter :: mu = 21, mv = 11, idim = 3
            type(fitpack_parametric_surface) :: s1, s2
            real(FP_REAL), allocatable :: u(:), v(:), f(:,:,:)

            u = [(i-1, i=1,mu)]
            v = [(u(2*i-1), i=1,mv)]
            f = reshape(dapasu, [mv,mu,idim], order=[1,3,2])

            ierr = s1%new_fit(u, v, f)
            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, PREFIX//'parametric surface fit failed: ', FITPACK_MESSAGE(ierr)
                success = .false.; return
            end if

            if (.not.check_roundtrip(s1, s2, 'fitpack_parametric_surface')) then
                success = .false.; return
            end if
        end block parametric_surface

    contains

        ! Double roundtrip helper: pack obj1 -> expand into obj2 -> pack obj2 -> compare buffers
        logical function check_roundtrip(obj1, obj2, name) result(ok)
            class(fitpack_fitter), intent(in)    :: obj1
            class(fitpack_fitter), intent(inout) :: obj2
            character(*), intent(in) :: name

            real(FP_COMM), allocatable :: buf1(:), buf2(:)
            integer(FP_SIZE) :: n1, n2

            ok = .false.

            ! Pack original
            n1 = obj1%comm_size()
            allocate(buf1(n1))
            call obj1%comm_pack(buf1)

            ! Expand into copy
            call obj2%comm_expand(buf1)

            ! Re-pack the copy
            n2 = obj2%comm_size()
            allocate(buf2(n2))
            call obj2%comm_pack(buf2)

            ! Check buffer sizes
            if (n1 /= n2) then
                print *, PREFIX//name//': buffer size mismatch: ', n1, ' vs ', n2
                return
            end if

            ! Check buffer contents, bit for bit
            if (.not.same_bits(buf1,buf2)) then
                print *, PREFIX//name//': buffer contents mismatch, max diff = ', maxval(abs(buf1-buf2))
                return
            end if

            ! Check base fields
            if (abs(obj1%smoothing - obj2%smoothing) > epsilon(one)) then
                print *, PREFIX//name//': smoothing mismatch'
                return
            end if
            if (abs(obj1%fp - obj2%fp) > epsilon(one)) then
                print *, PREFIX//name//': fp mismatch'
                return
            end if
            if (obj1%iopt /= obj2%iopt) then
                print *, PREFIX//name//': iopt mismatch'
                return
            end if
            if (size(obj1%c) /= size(obj2%c)) then
                print *, PREFIX//name//': c array size mismatch'
                return
            end if
            if (maxval(abs(obj1%c - obj2%c)) > epsilon(one)) then
                print *, PREFIX//name//': c values mismatch'
                return
            end if

            ok = .true.

        end function check_roundtrip

        ! Unit disk boundary for polar test
        pure real(FP_REAL) function unit_disk_boundary(v)
            real(FP_REAL), intent(in) :: v
            unit_disk_boundary = one
        end function unit_disk_boundary

    end function test_comm_roundtrips

    ! Integer and logical arrays return from the communication buffer with their size and their
    ! lower bound, and zeros fill the rest of the last slot
    logical function test_comm_packed_arrays() result(success)

       integer(FP_SIZE), parameter :: first(3) = [1,0,-2]

       integer(FP_SIZE), allocatable :: ints(:),ints2(:)
       logical(FP_BOOL), allocatable :: flags(:),flags2(:)
       integer(c_int8_t), allocatable :: bytes(:)
       real(FP_COMM), allocatable :: buffer(:)
       integer(FP_SIZE) :: i,j,n

       success = .true.

       do n = 0, 17
          do j = 1, size(first)

             allocate(ints(first(j):first(j)+n-1),flags(first(j):first(j)+n-1))
             ints(:)  = [(-7*i,i=1,n)]
             flags(:) = [(mod(i,3)/=0,i=1,n)]

             allocate(buffer(FP_COMM_SIZE(ints)),source=huge(0.0_FP_COMM))
             call FP_COMM_PACK(ints,buffer)
             call FP_COMM_EXPAND(ints2,buffer)
             bytes = transfer(buffer(2:),[0_c_int8_t])
             success = success .and. all(bytes(4*n+1:)==0)
             success = success .and. size(ints2)==n .and. lbound(ints2,1)==lbound(ints,1)
             if (success) success = all(ints2==ints)
             deallocate(buffer)

             allocate(buffer(FP_COMM_SIZE(flags)),source=huge(0.0_FP_COMM))
             call FP_COMM_PACK(flags,buffer)
             call FP_COMM_EXPAND(flags2,buffer)
             bytes = transfer(buffer(2:),[0_c_int8_t])
             success = success .and. all(bytes(n+1:)==0)
             success = success .and. size(flags2)==n .and. lbound(flags2,1)==lbound(flags,1)
             if (success) success = all(flags2.eqv.flags)
             deallocate(buffer)

             if (.not.success) then
                print *, '[test_comm_packed_arrays] n=',n,' lower bound=',lbound(ints,1),' returned: ', &
                         'integers ',size(ints2),lbound(ints2,1),', logicals ',size(flags2),lbound(flags2,1)
                return
             end if

             deallocate(ints,flags)

          end do
       end do

    end function test_comm_packed_arrays

    ! Two objects with the same data pack the same buffer, whatever their memory held before
    logical function test_comm_repeatable() result(success)

       integer, parameter :: m = 40

       type(fitpack_curve)             :: curve(2)
       type(fitpack_convex_curve)      :: convex(2)
       type(fitpack_parametric_curve)  :: pcurve(2)
       type(fitpack_constrained_curve) :: ccurve(2)
       type(fitpack_polar)             :: disk(2)

       real(FP_REAL)    :: x(m),r(m),a(m)
       integer(FP_FLAG) :: ierr(4)
       integer          :: i

       success = .false.

       x = linspace(zero,one,m)
       r = sqrt(x)
       a = modulo([(i*2.4_FP_REAL,i=1,m)],pi2)

       do i = 1, 2
          call fill_heap(real(i,FP_REAL)); call curve(i)%new_points(x,x**2)
          call fill_heap(real(i,FP_REAL)); call convex(i)%new_points(x,x**2)
          call fill_heap(real(i,FP_REAL)); call pcurve(i)%new_points(reshape([x,x**2],[2,m],order=[2,1]))
          call fill_heap(real(i,FP_REAL)); call ccurve(i)%new_points(reshape([x,x**2],[2,m],order=[2,1]))
          call fill_heap(real(i,FP_REAL)); call disk(i)%new_points(r*cos(a),r*sin(a),r**2,unit_disk)
       end do

       if (.not.all([same(curve(1),curve(2),'curve'),same(convex(1),convex(2),'convex curve'), &
                     same(pcurve(1),pcurve(2),'parametric curve'), &
                     same(ccurve(1),ccurve(2),'constrained curve'),same(disk(1),disk(2),'polar')])) return

       do i = 1, 2
          call fill_heap(real(i,FP_REAL))
          ierr = [curve(i)%fit(smoothing=0.1_FP_REAL),convex(i)%fit(smoothing=0.1_FP_REAL), &
                  int(pcurve(i)%fit(smoothing=0.1_FP_REAL),FP_FLAG),int(ccurve(i)%fit(smoothing=0.1_FP_REAL),FP_FLAG)]
          if (.not.all(FITPACK_SUCCESS(ierr))) then
             print *, '[test_comm_repeatable] fit: ierr=',ierr
             return
          end if
       end do

       success = all([same(curve(1),curve(2),'fitted curve'),same(convex(1),convex(2),'fitted convex curve'), &
                      same(pcurve(1),pcurve(2),'fitted parametric curve'), &
                      same(ccurve(1),ccurve(2),'fitted constrained curve')])

       contains

          pure real(FP_REAL) function unit_disk(v)
             real(FP_REAL), intent(in) :: v
             unit_disk = one
          end function unit_disk

          ! Leave a value in the free memory
          subroutine fill_heap(value)
             real(FP_REAL), intent(in) :: value
             type :: block_of_reals
                real(FP_REAL), allocatable :: x(:)
             end type block_of_reals
             type(block_of_reals), allocatable :: blocks(:)
             integer :: j
             allocate(blocks(400))
             do j = 1, size(blocks)
                allocate(blocks(j)%x(2*j),source=value)
             end do
          end subroutine fill_heap

          ! Compare all bits of the buffers of two objects
          logical function same(one_object,other,name)
             class(fitpack_fitter), intent(in) :: one_object,other
             character(*), intent(in) :: name
             real(FP_COMM), allocatable :: buf1(:),buf2(:)

             allocate(buf1(one_object%comm_size()),buf2(other%comm_size()),source=0.0_FP_COMM)
             call one_object%comm_pack(buf1)
             call other%comm_pack(buf2)

             same = same_bits(buf1,buf2)
             if (.not.same) print *, '[test_comm_repeatable] two buffers of the same ',name,' differ'
          end function same

    end function test_comm_repeatable

    ! Every C entry of the core routines is a public name of its module
    logical function test_core_c_names() result(success)

       success = all([c_associated(c_funloc(splint_c)),c_associated(c_funloc(fourco_c)), &
                      c_associated(c_funloc(sproot_c)),c_associated(c_funloc(surfit_c)), &
                      c_associated(c_funloc(regrid_c)),c_associated(c_funloc(polar_c)), &
                      c_associated(c_funloc(pogrid_c)),c_associated(c_funloc(sphere_c)), &
                      c_associated(c_funloc(spgrid_c)),c_associated(c_funloc(parsur_c)), &
                      c_associated(c_funloc(bispeu_c)),c_associated(c_funloc(bispev_c)), &
                      c_associated(c_funloc(parder_c))])

       if (.not.success) print *, '[test_core_c_names] a C entry has no address'

    end function test_core_c_names

    ! A curve has no value and no derivative before its first fit
    logical function test_eval_without_fit() result(success)

       type(fitpack_curve) :: curve
       real(FP_REAL)       :: x(5),y(5),wrk(7)
       integer(FP_FLAG)    :: ierr(8)
       integer             :: i
       real(FP_REAL)       :: a(1),b(1),d(4)

       x = linspace(zero,one,5)

       ! No data
       success = nan_results(1)

       ! Data, but no fit
       call curve%new_points(x,x**2)
       success = nan_results(3) .and. success

       ! A fit whose knots do not make a cubic spline: the core routines return the error
       success = curve%interpolate()==FITPACK_INTERPOLATING_OK .and. curve%order==3 .and. success
       curve%knots = 7
       success = nan_results(5) .and. success

       ! Core routines: a cubic spline has at least 8 knots
       call splev([(real(i,FP_REAL),i=1,7)],7_FP_SIZE,[(one,i=1,7)],3_FP_SIZE,x,y,5_FP_SIZE, &
                  OUTSIDE_EXTRAPOLATE,ierr(7))
       call splder([(real(i,FP_REAL),i=1,7)],7_FP_SIZE,[(one,i=1,7)],3_FP_SIZE,1_FP_SIZE,x,y,5_FP_SIZE, &
                   OUTSIDE_EXTRAPOLATE,wrk,ierr(8))

       success = success .and. all(ierr==FITPACK_INPUT_ERROR)
       if (.not.success) print *, '[test_eval_without_fit] ierr=',ierr

       contains

          !> Every evaluation is NaN, with and without the error flag
          logical function nan_results(j)
             integer, intent(in) :: j

             integer(FP_FLAG) :: ier

             y = zero
             y = curve%eval(x)
             nan_results = all(ieee_is_nan(y))
             y = zero
             y = curve%eval(x,ierr(j))
             nan_results = nan_results .and. all(ieee_is_nan(y))
             y = zero
             y = curve%dfdx(x,1,ierr(j+1))
             nan_results = nan_results .and. all(ieee_is_nan(y))

             ! All derivatives, the integral and the Fourier coefficients
             d = zero
             d = curve%dfdx_all(half)
             nan_results = nan_results .and. all(ieee_is_nan(d))
             d = zero
             d = curve%dfdx_all(half,ier)
             nan_results = nan_results .and. all(ieee_is_nan(d)) .and. ier==FITPACK_INPUT_ERROR
             nan_results = nan_results .and. ieee_is_nan(curve%integral(zero,one))
             call curve%fourier_coefficients([one],a,b,ier)
             nan_results = nan_results .and. all(ieee_is_nan([a,b])) .and. ier==FITPACK_INSUFFICIENT_KNOTS

          end function nan_results

    end function test_eval_without_fit

    ! The zeros of a curve, and the evaluations of the parametric curves and surfaces, before the first
    ! fit and with too few knots
    logical function test_all_results_without_fit() result(success)

       type(fitpack_curve)              :: curve
       type(fitpack_parametric_curve)   :: pcurve
       type(fitpack_parametric_surface) :: psurf
       real(FP_REAL)    :: x(6),z(6,6,3)
       integer          :: i

       x = linspace(zero,one,6)
       forall (i=1:3) z(:,:,i) = spread(x**i,2,6)

       ! No data
       success = no_zeros() .and. pcurve_is_nan() .and. psurf_is_nan()

       ! Data, but no fit
       call curve%new_points(x,x**2)
       call pcurve%new_points(transpose(z(:,1,1:2)))
       call psurf%new_points(x,x,z)
       success = success .and. no_zeros() .and. pcurve_is_nan() .and. psurf_is_nan()

       ! Fits whose knots do not make a cubic spline
       success = success .and. FITPACK_SUCCESS(curve%interpolate())  &
                         .and. FITPACK_SUCCESS(pcurve%interpolate()) &
                         .and. FITPACK_SUCCESS(psurf%interpolate())
       curve%knots  = 7
       pcurve%knots = 7
       psurf%knots  = [8,7]
       success = success .and. no_zeros() .and. pcurve_is_nan() .and. psurf_is_nan()

       contains

          logical function no_zeros() result(ok)
             integer(FP_FLAG) :: flag

             ok = size(curve%zeros(flag))==0
             ok = ok .and. flag==FITPACK_INSUFFICIENT_KNOTS
             if (.not.ok) print *, '[test_all_results_without_fit] zeros: ',flag

          end function no_zeros

          logical function pcurve_is_nan() result(ok)
             integer(FP_FLAG) :: flag(5)

             ok = all(ieee_is_nan(pcurve%eval(x,flag(1))))
             ok = ok .and. all(ieee_is_nan(pcurve%eval(half,flag(2))))
             ok = ok .and. all(ieee_is_nan(pcurve%dfdx(x,1,flag(3))))
             ok = ok .and. all(ieee_is_nan(pcurve%dfdx(half,1,flag(4))))
             ok = ok .and. all(ieee_is_nan(pcurve%dfdx_all(half,flag(5))))
             ok = ok .and. all(flag==FITPACK_INPUT_ERROR)
             if (.not.ok) print *, '[test_all_results_without_fit] parametric curve: ',flag

          end function pcurve_is_nan

          logical function psurf_is_nan() result(ok)
             integer(FP_FLAG) :: flag(2)

             ok = all(ieee_is_nan(psurf%eval(x,x,flag(1))))
             ok = ok .and. all(ieee_is_nan(psurf%eval(half,half,flag(2))))
             ok = ok .and. all(flag==FITPACK_INPUT_ERROR)
             if (.not.ok) print *, '[test_all_results_without_fit] parametric surface: ',flag

          end function psurf_is_nan

    end function test_all_results_without_fit





    ! Test that `use fitpack` alone provides access to constants, error flags,
    ! and new methods (eval, mse, interpolate, least_squares on surface/curve)
    logical function test_umbrella_api() result(success)

       type(fitpack_curve) :: curve
       type(fitpack_parametric_curve) :: pcurve
       type(fitpack_surface) :: surf
       type(fitpack_grid_surface) :: gsurf
       integer(FP_FLAG) :: ierr
       real(FP_REAL) :: mse_val
       real(FP_REAL), allocatable :: fscatter(:),fgrid(:,:)

       ! Curve test data
       integer, parameter :: NC = 50
       real(FP_REAL) :: xc(NC),yc(NC)
       real(FP_REAL) :: pcxy(2,NC)

       ! Surface test data: 5x5 scattered grid
       integer, parameter :: NX = 5, NY = 5, NS = NX*NY
       real(FP_REAL) :: xs(NS),ys(NS),zs(NS),xg(NX),yg(NY),zg(NY,NX)

       integer :: i,j

       success = .false.

       ! ---- Verify constants are accessible from `use fitpack` ----
       ! (These would not compile if not re-exported)
       if (FITPACK_OK /= 0) return
       if (IOPT_NEW_SMOOTHING /= 0) return
       if (OUTSIDE_NEAREST_BND /= 3) return
       if (abs(pi - atan2(zero,-one)) > epsilon(one)) return

       ! ---- Test curve least_squares ----
       xc = linspace(zero,pi,NC)
       yc = sin(xc)
       ierr = curve%new_fit(xc,yc)
       if (.not.FITPACK_SUCCESS(ierr)) return

       mse_val = curve%mse()
       ierr = curve%least_squares()
       if (.not.FITPACK_SUCCESS(ierr)) return

       ! ---- Test parametric curve interpolate/least_squares ----
       pcxy(1,:) = cos(xc)
       pcxy(2,:) = sin(xc)

       ! Smoothing fit, then interpolation: fp must be zero
       ierr = pcurve%new_fit(pcxy)
       if (.not.FITPACK_SUCCESS(ierr)) return
       ierr = pcurve%interpolate()
       if (.not.FITPACK_SUCCESS(ierr)) return
       if (pcurve%mse() > zero) return

       ! Least squares with knot reset: large smoothing -> fewer knots -> fp > 0
       ierr = pcurve%least_squares(smoothing=real(NC,FP_REAL),reset_knots=.true.)
       if (.not.FITPACK_SUCCESS(ierr)) return
       if (.not. pcurve%mse() > zero) return

       ! ---- Test fitpack_surface eval, eval_ongrid, mse ----
       xg = linspace(-one,one,NX)
       yg = linspace(-one,one,NY)

       ! Generate scattered points from the grid
       call meshgrid(xg, yg, xs, ys)
       zs = xs**2 + ys**2

       ierr = surf%new_fit(xs,ys,zs)
       if (.not.FITPACK_SUCCESS(ierr)) return

       ! Evaluate at all scattered points
       fscatter = surf%eval(xs,ys,ierr)
       if (.not.FITPACK_SUCCESS(ierr)) return

       ! Evaluate on a grid
       fgrid = surf%eval_ongrid(xg,yg,ierr)
       if (.not.FITPACK_SUCCESS(ierr)) return
       if (size(fgrid,1)/=NY .or. size(fgrid,2)/=NX) return

       ! MSE
       mse_val = surf%mse()

       ! Interpolate
       ierr = surf%interpolate()
       if (.not.FITPACK_SUCCESS(ierr)) return

       ! Least squares (after interpolation, knots are set)
       ierr = surf%least_squares()
       if (.not.FITPACK_SUCCESS(ierr)) return

       ! ---- Test grid_surface mse ----
       do j = 1,NX
          zg(:,j) = xg(j)**2 + yg**2
       end do

       ierr = gsurf%new_fit(xg,yg,zg)
       if (.not.FITPACK_SUCCESS(ierr)) return

       mse_val = gsurf%mse()

       success = .true.

    end function test_umbrella_api

    !> Test convex curve fitting (concon) using mncoco test data
    logical function test_convex_fit() result(success)

        integer(FP_SIZE), parameter :: m = 16
        type(fitpack_convex_curve) :: curve
        real(FP_REAL) :: x(m),y(m),w(m),v(m),s2(m)
        real(FP_REAL) :: s(3)
        integer(FP_FLAG) :: ierr
        integer(FP_SIZE) :: is

        success = .false.

        ! mncoco test data
        x = [0.1_FP_REAL,0.3_FP_REAL,0.5_FP_REAL,0.7_FP_REAL,0.9_FP_REAL, &
             1.25_FP_REAL,1.75_FP_REAL,2.25_FP_REAL,2.75_FP_REAL,3.5_FP_REAL, &
             4.5_FP_REAL,5.5_FP_REAL,6.5_FP_REAL,7.5_FP_REAL,8.5_FP_REAL,9.5_FP_REAL]
        y = [0.124_FP_REAL,0.234_FP_REAL,0.256_FP_REAL,0.277_FP_REAL,0.278_FP_REAL, &
             0.291_FP_REAL,0.308_FP_REAL,0.311_FP_REAL,0.315_FP_REAL,0.322_FP_REAL, &
             0.317_FP_REAL,0.326_FP_REAL,0.323_FP_REAL,0.321_FP_REAL,0.322_FP_REAL, &
             0.328_FP_REAL]

        w = one
        w(1) = 10.0_FP_REAL
        w(2) = 3.0_FP_REAL
        w(16) = 10.0_FP_REAL

        ! Concave constraints
        v = one

        s = [0.2_FP_REAL, 0.04_FP_REAL, 0.0002_FP_REAL]

        ! First fit
        call curve%new_points(x,y,w)
        ierr = curve%set_convexity(v)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_convex_fit] set_convexity failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        do is=1,3

            ierr = curve%fit(smoothing=s(is),keep_knots=(is>1))

            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, '[test_convex_fit] fit failed at s=',s(is),': ', FITPACK_MESSAGE(ierr)
                return
            end if

            ! Evaluate second derivative at data points
            s2 = curve%dfdx(x,order=2,ierr=ierr)
            if (.not.FITPACK_SUCCESS(ierr)) then
                print *, '[test_convex_fit] derivative failed: ', FITPACK_MESSAGE(ierr)
                return
            end if

            ! Check concavity: s''(x) <= 0 at all data points (with small tolerance)
            if (any(s2 > 1.0e-6_FP_REAL)) then
                print *, '[test_convex_fit] concavity violated at s=',s(is)
                print *, '  max s''(x) = ', maxval(s2)
                return
            end if

        end do

        success = .true.

    end function test_convex_fit

    !> Test convex least-squares fitting (cocosp) using mncosp test data
    logical function test_convex_least_squares() result(success)

        integer(FP_SIZE), parameter :: m = 10
        type(fitpack_convex_curve) :: curve
        real(FP_REAL) :: x(m),y(m),w(m),v_convex(m),v_concave(m),s2(m)
        integer(FP_FLAG) :: ierr

        success = .false.

        ! mncosp test data
        x = [0.25_FP_REAL,0.5_FP_REAL,0.75_FP_REAL,1.25_FP_REAL,1.75_FP_REAL, &
             2.25_FP_REAL,2.75_FP_REAL,3.25_FP_REAL,6.25_FP_REAL,12.25_FP_REAL]
        y = [17.0_FP_REAL,15.2_FP_REAL,13.8_FP_REAL,12.2_FP_REAL,11.0_FP_REAL, &
             10.1_FP_REAL,9.4_FP_REAL,8.6_FP_REAL,6.1_FP_REAL,3.5_FP_REAL]
        w = one

        ! Convex constraints (v=-1 => s'' >= 0)
        v_convex  = -one
        ! Concave constraints (v=1 => s'' <= 0)
        v_concave = one

        ! First: fit with concon to establish knots, then least-squares with cocosp
        call curve%new_points(x,y,w)
        ierr = curve%set_convexity(v_convex)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_convex_least_squares] set_convexity failed'
            return
        end if

        ! Use reset_knots to first fit via concon, then do least-squares via cocosp
        ierr = curve%least_squares(smoothing=1.0e+10_FP_REAL,reset_knots=.true.)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_convex_least_squares] convex LS failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Check convexity: s''(x) >= 0 at data points
        s2 = curve%dfdx(x,order=2,ierr=ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_convex_least_squares] derivative failed'
            return
        end if
        if (any(s2 < -1.0e-6_FP_REAL)) then
            print *, '[test_convex_least_squares] convexity violated'
            print *, '  min s''(x) = ', minval(s2)
            return
        end if

        ! Now test concave
        call curve%new_points(x,y,w)
        ierr = curve%set_convexity(v_concave)
        if (.not.FITPACK_SUCCESS(ierr)) return

        ierr = curve%least_squares(smoothing=1.0e+10_FP_REAL,reset_knots=.true.)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_convex_least_squares] concave LS failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        s2 = curve%dfdx(x,order=2,ierr=ierr)
        if (.not.FITPACK_SUCCESS(ierr)) return
        if (any(s2 > 1.0e-6_FP_REAL)) then
            print *, '[test_convex_least_squares] concavity violated'
            print *, '  max s''(x) = ', maxval(s2)
            return
        end if

        success = .true.

    end function test_convex_least_squares

    !> Test knot insertion for a standard curve
    logical function test_insert_knot() result(success)

        integer, parameter :: N = 50
        type(fitpack_curve) :: curve
        real(FP_REAL) :: x(N), y(N), xtest(20), y_before(20), y_after(20)
        integer(FP_SIZE) :: knots_before
        integer(FP_FLAG) :: ierr
        real(FP_REAL) :: midpt

        success = .false.

        ! Generate sine curve data
        x = linspace(zero, pi2, N)
        y = sin(x)

        ierr = curve%new_fit(x,y,smoothing=zero)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_insert_knot] fit failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Evaluate at test points before insertion
        xtest = linspace(0.1_FP_REAL, pi2 - 0.1_FP_REAL, 20)
        y_before = curve%eval(xtest)
        knots_before = curve%knots

        ! Insert a knot at the midpoint
        midpt = half*(curve%xleft + curve%xright)
        call curve%insert_knot(midpt,ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_insert_knot] insert_knot failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Verify knot count increased by 1
        if (curve%knots /= knots_before + 1) then
            print *, '[test_insert_knot] expected knots=',knots_before+1,' got ',curve%knots
            return
        end if

        ! Evaluate after insertion — values must match to machine precision
        y_after = curve%eval(xtest)
        if (maxval(abs(y_before - y_after)) > 100*epsilon(one)) then
            print *, '[test_insert_knot] values changed after insertion!'
            print *, '  max diff = ', maxval(abs(y_before - y_after))
            return
        end if

        success = .true.

    end function test_insert_knot

    !> Test knot insertion for a periodic curve
    logical function test_insert_knot_periodic() result(success)

        integer, parameter :: N = 200
        type(fitpack_periodic_curve) :: curve
        real(FP_REAL) :: x(N), y(N), xtest(20), y_before(20), y_after(20)
        integer(FP_SIZE) :: knots_before
        integer(FP_FLAG) :: ierr
        real(FP_REAL) :: midpt

        success = .false.

        ! Generate periodic function data (cos+sin is periodic on [0,2pi])
        x = linspace(zero, pi2, N)
        y = cos(x) + sin(2*x)

        ierr = curve%new_fit(x,y,smoothing=zero)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_insert_knot_periodic] fit failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Evaluate at test points before insertion
        xtest = linspace(0.1_FP_REAL, pi2 - 0.1_FP_REAL, 20)
        y_before = curve%eval(xtest)
        knots_before = curve%knots

        ! Insert a knot at the midpoint
        midpt = half*(curve%xleft + curve%xright)
        call curve%insert_knot(midpt,ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_insert_knot_periodic] insert_knot failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Verify knot count increased by 1
        if (curve%knots /= knots_before + 1) then
            print *, '[test_insert_knot_periodic] expected knots=',knots_before+1,' got ',curve%knots
            return
        end if

        ! Evaluate after insertion — values must match to machine precision
        y_after = curve%eval(xtest)
        if (maxval(abs(y_before - y_after)) > 100*epsilon(one)) then
            print *, '[test_insert_knot_periodic] values changed after insertion!'
            print *, '  max diff = ', maxval(abs(y_before - y_after))
            return
        end if

        success = .true.

    end function test_insert_knot_periodic

    !> More insertions than new_points has storage for: all operations and a later fit still work
    logical function test_insert_many_knots() result(success)

        integer, parameter :: N = 21

        type(fitpack_curve)          :: curve
        type(fitpack_periodic_curve) :: periodic
        type(fitpack_convex_curve)   :: convex
        real(FP_REAL) :: x(N)

        success = .true.

        x = linspace(zero,pi2,N)
        call insert_many(curve,sin(x),'curve')
        call insert_many(periodic,sin(x),'periodic curve')
        call insert_many(convex,exp(half*x),'convex curve')

        contains

            subroutine insert_many(spline,y,name)
                class(fitpack_curve), intent(inout) :: spline
                real(FP_REAL), intent(in) :: y(N)
                character(*), intent(in) :: name

                integer(FP_FLAG) :: ierr,ierr1
                integer(FP_SIZE) :: nest,knots
                real(FP_REAL)    :: xe(50),ye(50),sine(2),cosine(2),sine1(2),cosine1(2),area
                logical          :: ok

                xe = linspace(0.01_FP_REAL,6.2_FP_REAL,50)

                call spline%new_points(x,y)
                nest  = spline%nest
                ierr  = spline%fit(smoothing=1.0e-6_FP_REAL)
                knots = spline%knots
                ye    = spline%eval(xe)
                area  = spline%integral(zero,pi2)
                call spline%fourier_coefficients([one,two],sine,cosine,ierr1)
                ok    = FITPACK_SUCCESS(ierr) .and. FITPACK_SUCCESS(ierr1)

                call spline%insert_knot(linspace(0.02_FP_REAL,6.0_FP_REAL,int(nest)),ierr)
                ok = ok .and. FITPACK_SUCCESS(ierr) .and. spline%knots==knots+nest
                ok = ok .and. all(abs(spline%eval(xe)-ye)<1.0e-12_FP_REAL)
                ok = ok .and. abs(spline%integral(zero,pi2)-area)<1.0e-12_FP_REAL

                call spline%fourier_coefficients([one,two],sine1,cosine1,ierr)
                ok = ok .and. FITPACK_SUCCESS(ierr) .and. all(abs([sine1-sine,cosine1-cosine])<1.0e-10_FP_REAL)

                ierr = spline%fit(smoothing=1.0e-6_FP_REAL)
                ok   = ok .and. FITPACK_SUCCESS(ierr) .and. spline%knots==knots
                ok   = ok .and. all(abs(spline%eval(xe)-ye)<1.0e-12_FP_REAL)

                if (ok) return
                print *, '[test_insert_many_knots] ',name,': ierr=',ierr,ierr1,' knots=',knots,spline%knots, &
                         ' error=',maxval(abs(spline%eval(xe)-ye)),abs([sine1-sine,cosine1-cosine])
                success = .false.

            end subroutine insert_many

    end function test_insert_many_knots

    !> The curve of a surface cross-section has a spline, and no data points: all operations on the spline
    !> give the values of the surface, also after many knot insertions; a fit is refused and changes nothing
    logical function test_cross_section_operations() result(success)

        integer, parameter :: N = 12, M = 25, PANELS = 500
        real(FP_REAL), parameter :: TOL = 1.0e-12_FP_REAL

        type(fitpack_surface)      :: surf
        type(fitpack_grid_surface) :: gsurf
        type(fitpack_curve)        :: section
        real(FP_REAL), dimension(N*N) :: xs,ys
        real(FP_REAL), dimension(M)   :: xe,fixed
        real(FP_REAL)    :: xg(N),zg(N,N)
        integer(FP_FLAG) :: ierr(2)

        success = .true.

        xg = linspace(zero,one,N)
        call meshgrid(xg,xg,ys,xs)
        zg = reshape(sin(three*xs+one)*cos(two*ys),[N,N])

        xe    = linspace(zero,one,M)
        fixed = 0.4_FP_REAL

        ierr(1) = surf%new_fit(xs,ys,reshape(zg,[N*N]),smoothing=1.0e-6_FP_REAL)
        section = surf%cross_section(fixed(1),along_y=.true.,ierr=ierr(2))
        call check(logical(all(FITPACK_SUCCESS(ierr))),'surface','fit')
        call operations('surface',section,surf%eval(fixed,xe),surf%dfdx(fixed,xe,0,1))

        ierr(1) = gsurf%new_fit(xg,xg,zg,smoothing=zero)
        section = gsurf%cross_section(fixed(1),along_y=.false.,ierr=ierr(2))
        call check(logical(all(FITPACK_SUCCESS(ierr))),'grid surface','fit')
        call operations('grid surface',section,gsurf%eval(xe,fixed),gsurf%dfdx(xe,fixed,1,0))

        contains

            subroutine operations(name,curve,value,slope)
                character(*), intent(in) :: name
                type(fitpack_curve), intent(inout) :: curve
                real(FP_REAL), dimension(M), intent(in) :: value,slope

                type(fitpack_curve) :: received
                real(FP_COMM), allocatable :: buffer(:)
                integer(FP_SIZE) :: knots,nest
                integer(FP_FLAG) :: ierr
                integer          :: i,growths

                knots = curve%knots
                call check(curve%m==0 .and. knots>=10,name,'section')
                call spline_values(name,curve,value,slope)

                call check(all([curve%fit(),curve%fit(smoothing=one,order=DEGREE_5), &
                                curve%interpolate(),curve%interpolate(order=DEGREE_5), &
                                curve%interpolate_ends(),curve%interpolate_taut(), &
                                curve%least_squares(),curve%least_squares(reset_knots=.true.)] &
                               ==FITPACK_INPUT_ERROR),name,'fit without data points')
                call check(curve%knots==knots .and. curve%order==DEGREE_3,name,'spline after a refused fit')
                call spline_values(name//', refused fit',curve,value,slope)

                allocate(buffer(curve%comm_size()))
                call curve%comm_pack(buffer)
                call received%comm_expand(buffer)
                call received%insert_knot([0.23_FP_REAL,0.57_FP_REAL],ierr)
                call check(FITPACK_SUCCESS(ierr) .and. received%knots==knots+2,name,'insertion after expand')
                call spline_values(name//', expanded',received,value,slope)

                ! Different positions, that are not knots, until the storage has grown twice
                growths = 0
                do i=1,1000
                    nest = curve%nest
                    call curve%insert_knot(modulo(i*0.618033988749895_FP_REAL,one),ierr)
                    if (curve%nest>nest) growths = growths+1
                    if (growths==2 .or. .not.FITPACK_SUCCESS(ierr)) exit
                end do
                call check(growths==2 .and. curve%knots==knots+i,name,'insertions')
                call spline_values(name//', more knots',curve,value,slope)

                call curve%destroy()
                call check(curve%knots==0 .and. .not.allocated(curve%t),name,'destroy')

            end subroutine operations

            !> All values of the spline; its integrals are compared with those of the Simpson rule
            subroutine spline_values(name,curve,value,slope)
                character(*), intent(in) :: name
                type(fitpack_curve), intent(inout) :: curve
                real(FP_REAL), dimension(M), intent(in) :: value,slope

                real(FP_REAL), parameter   :: alpha(3) = [zero,one,four]
                real(FP_REAL), allocatable :: roots(:)
                real(FP_REAL)    :: x(0:2*PANELS),weighted(0:2*PANELS),sine(3),cosine(3),taylor(4)
                integer(FP_FLAG) :: ierr
                integer          :: i

                call check(all(abs(curve%eval(xe)-value)<TOL),name,'values')
                call check(all(abs(curve%dfdx(xe,1)-slope)<100*TOL),name,'slopes')

                taylor = curve%dfdx_all(xe(2),ierr)
                call check(all(abs(taylor(1:2)-[value(2),slope(2)])<100*TOL),name,'all derivatives')

                roots = curve%zeros(ierr)
                call check(FITPACK_SUCCESS(ierr) .and. size(roots)==1,name,'number of zeros')
                call check(all(abs(curve%eval(roots))<TOL),name,'zeros')

                x = linspace(zero,one,2*PANELS+1)
                weighted = curve%eval(x)*merge(four,two,mod([(i,i=0,2*PANELS)],2)==1)/(6*PANELS)
                weighted([0,2*PANELS]) = half*weighted([0,2*PANELS])
                call check(abs(curve%integral(zero,one)-sum(weighted))<100*TOL,name,'integral')

                call curve%fourier_coefficients(alpha,sine,cosine,ierr)
                call check(logical(FITPACK_SUCCESS(ierr)),name,'Fourier coefficients')
                do i=1,3
                    call check(abs(sine(i)-sum(weighted*sin(alpha(i)*x)))<100*TOL .and. &
                               abs(cosine(i)-sum(weighted*cos(alpha(i)*x)))<100*TOL,name,'Fourier integrals')
                end do

            end subroutine spline_values

            subroutine check(ok,name,what)
                logical, intent(in) :: ok
                character(*), intent(in) :: name,what
                if (ok) return
                print *, '[test_cross_section_operations] ',name,': ',what
                success = .false.
            end subroutine check

    end function test_cross_section_operations

    !> Test double integration of surface over rectangular domain
    logical function test_surface_integral() result(success)

        type(fitpack_surface) :: surf
        type(fitpack_grid_surface) :: gsurf
        integer(FP_FLAG) :: ierr
        real(FP_REAL) :: val, exact
        real(FP_REAL), parameter :: TOL = 5.0e-2_FP_REAL

        integer, parameter :: NX = 10, NY = 10, NS = NX*NY
        real(FP_REAL) :: xg(NX), yg(NY), zg(NY,NX)
        real(FP_REAL) :: xs(NS), ys(NS), zs(NS)
        integer :: j

        success = .false.

        ! Grid data for z = x*y on [0,1] x [0,1]
        xg = linspace(zero, one, NX)
        yg = linspace(zero, one, NY)
        do j = 1, NX
            zg(:,j) = xg(j) * yg
        end do

        ! Scattered data from the same grid
        call meshgrid(xg, yg, xs, ys)
        zs = xs * ys

        ! Fit scattered surface
        ierr = surf%new_fit(xs, ys, zs, smoothing=zero)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_surface_integral] scattered fit failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Integral over full domain: int_0^1 int_0^1 x*y dx dy = 0.25
        exact = 0.25_FP_REAL
        val = surf%integral([zero,zero], [one,one])
        if (abs(val - exact) > TOL) then
            print *, '[test_surface_integral] scattered full domain: expected', exact, ' got', val
            return
        end if

        ! Integral over sub-domain: int_0^0.5 int_0^0.5 x*y dx dy = 0.015625
        exact = 0.015625_FP_REAL
        val = surf%integral([zero,zero], [half,half])
        if (abs(val - exact) > TOL) then
            print *, '[test_surface_integral] scattered sub-domain: expected', exact, ' got', val
            return
        end if

        ! Fit gridded surface
        ierr = gsurf%new_fit(xg, yg, zg, smoothing=zero)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_surface_integral] gridded fit failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Integral over full domain
        exact = 0.25_FP_REAL
        val = gsurf%integral([zero,zero], [one,one])
        if (abs(val - exact) > TOL) then
            print *, '[test_surface_integral] gridded full domain: expected', exact, ' got', val
            return
        end if

        ! Integral over sub-domain: int_0^0.5 int_0^0.5 x*y dx dy = 0.015625
        exact = 0.015625_FP_REAL
        val = gsurf%integral([zero,zero], [half,half])
        if (abs(val - exact) > TOL) then
            print *, '[test_surface_integral] gridded sub-domain: expected', exact, ' got', val
            return
        end if

        success = .true.

    end function test_surface_integral

    !> Test cross-section extraction from a bivariate surface
    logical function test_cross_section() result(success)

        type(fitpack_surface) :: surf
        type(fitpack_grid_surface) :: gsurf
        type(fitpack_curve) :: cs
        integer(FP_FLAG) :: ierr
        real(FP_REAL) :: yeval(5), feval(5), exact(5)
        real(FP_REAL), parameter :: TOL = 5.0e-2_FP_REAL

        integer, parameter :: NX = 10, NY = 10, NS = NX*NY
        real(FP_REAL) :: xg(NX), yg(NY), zg(NY,NX)
        real(FP_REAL) :: xs(NS), ys(NS), zs(NS)
        integer :: j

        success = .false.

        ! Grid data for z = x*y on [0,1] x [0,1]
        xg = linspace(zero, one, NX)
        yg = linspace(zero, one, NY)
        do j = 1, NX
            zg(:,j) = xg(j) * yg
        end do

        ! Scattered data
        call meshgrid(xg, yg, xs, ys)
        zs = xs * ys

        yeval = linspace(0.1_FP_REAL, 0.9_FP_REAL, 5)

        ! --- Scattered surface ---
        ierr = surf%new_fit(xs, ys, zs, smoothing=zero)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_cross_section] scattered fit failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! y-profile at u=0.5: f(y) = 0.5*y
        cs = surf%cross_section(half, along_y=.true., ierr=ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_cross_section] scattered y-profile failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Validate curve order and knots match the profiled direction
        if (cs%order /= surf%order(2)) then
            print *, '[test_cross_section] scattered y-profile order mismatch: expected', surf%order(2), ' got', cs%order
            return
        end if
        if (cs%knots /= surf%knots(2)) then
            print *, '[test_cross_section] scattered y-profile knots mismatch: expected', surf%knots(2), ' got', cs%knots
            return
        end if

        feval = cs%eval(yeval)
        exact = half * yeval
        if (maxval(abs(feval - exact)) > TOL) then
            print *, '[test_cross_section] scattered y-profile error:', maxval(abs(feval - exact))
            return
        end if

        ! x-profile at u=0.3: g(x) = 0.3*x
        cs = surf%cross_section(0.3_FP_REAL, along_y=.false., ierr=ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_cross_section] scattered x-profile failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Validate curve order and knots match the profiled direction
        if (cs%order /= surf%order(1)) then
            print *, '[test_cross_section] scattered x-profile order mismatch: expected', surf%order(1), ' got', cs%order
            return
        end if
        if (cs%knots /= surf%knots(1)) then
            print *, '[test_cross_section] scattered x-profile knots mismatch: expected', surf%knots(1), ' got', cs%knots
            return
        end if

        feval = cs%eval(yeval)
        exact = 0.3_FP_REAL * yeval
        if (maxval(abs(feval - exact)) > TOL) then
            print *, '[test_cross_section] scattered x-profile error:', maxval(abs(feval - exact))
            return
        end if

        ! --- Gridded surface ---
        ierr = gsurf%new_fit(xg, yg, zg, smoothing=zero)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_cross_section] gridded fit failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! y-profile at u=0.5
        cs = gsurf%cross_section(half, along_y=.true., ierr=ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_cross_section] gridded y-profile failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        if (cs%order /= gsurf%order(2)) then
            print *, '[test_cross_section] gridded y-profile order mismatch: expected', gsurf%order(2), ' got', cs%order
            return
        end if

        feval = cs%eval(yeval)
        exact = half * yeval
        if (maxval(abs(feval - exact)) > TOL) then
            print *, '[test_cross_section] gridded y-profile error:', maxval(abs(feval - exact))
            return
        end if

        ! x-profile at u=0.3: g(x) = 0.3*x
        cs = gsurf%cross_section(0.3_FP_REAL, along_y=.false., ierr=ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_cross_section] gridded x-profile failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        if (cs%order /= gsurf%order(1)) then
            print *, '[test_cross_section] gridded x-profile order mismatch: expected', gsurf%order(1), ' got', cs%order
            return
        end if

        feval = cs%eval(yeval)
        exact = 0.3_FP_REAL * yeval
        if (maxval(abs(feval - exact)) > TOL) then
            print *, '[test_cross_section] gridded x-profile error:', maxval(abs(feval - exact))
            return
        end if

        success = .true.

    end function test_cross_section

    !> Test derivative spline computation from a bivariate surface
    logical function test_derivative_spline() result(success)

        type(fitpack_grid_surface) :: gsurf, dsurf
        type(fitpack_surface) :: surf, dsurf_s
        integer(FP_FLAG) :: ierr
        real(FP_REAL), parameter :: TOL = 5.0e-2_FP_REAL

        integer, parameter :: NX = 10, NY = 10, NS = NX*NY
        real(FP_REAL) :: xg(NX), yg(NY), zg(NY,NX)
        real(FP_REAL) :: xs(NS), ys(NS), zs(NS)
        real(FP_REAL) :: xeval(3), yeval(3), fgrid(3,3)
        integer :: i, j

        success = .false.

        ! Grid data for z = x*y on [0,1] x [0,1]
        xg = linspace(zero, one, NX)
        yg = linspace(zero, one, NY)
        do j = 1, NX
            zg(:,j) = xg(j) * yg
        end do

        ! Evaluation grid
        xeval = linspace(0.2_FP_REAL, 0.8_FP_REAL, 3)
        yeval = linspace(0.2_FP_REAL, 0.8_FP_REAL, 3)

        ! --- Gridded surface ---
        ierr = gsurf%new_fit(xg, yg, zg, smoothing=zero)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_derivative_spline] gridded fit failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! ds/dx = y
        dsurf = gsurf%derivative_spline(1_FP_SIZE, 0_FP_SIZE, ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_derivative_spline] gridded ds/dx failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Verify reduced order: kx drops by 1, ky unchanged
        if (dsurf%order(1) /= gsurf%order(1) - 1) then
            print *, '[test_derivative_spline] gridded ds/dx order(1) mismatch: expected', &
                     gsurf%order(1)-1, ' got', dsurf%order(1)
            return
        end if
        if (dsurf%order(2) /= gsurf%order(2)) then
            print *, '[test_derivative_spline] gridded ds/dx order(2) mismatch: expected', &
                     gsurf%order(2), ' got', dsurf%order(2)
            return
        end if

        ! Verify reduced knots: nx drops by 2, ny unchanged
        if (dsurf%knots(1) /= gsurf%knots(1) - 2) then
            print *, '[test_derivative_spline] gridded ds/dx knots(1) mismatch: expected', &
                     gsurf%knots(1)-2, ' got', dsurf%knots(1)
            return
        end if
        if (dsurf%knots(2) /= gsurf%knots(2)) then
            print *, '[test_derivative_spline] gridded ds/dx knots(2) mismatch: expected', &
                     gsurf%knots(2), ' got', dsurf%knots(2)
            return
        end if

        fgrid = dsurf%eval_ongrid(xeval, yeval, ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_derivative_spline] gridded ds/dx eval failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! fgrid(j,i) should be approximately yeval(j)
        do i = 1, 3
            do j = 1, 3
                if (abs(fgrid(j,i) - yeval(j)) > TOL) then
                    print *, '[test_derivative_spline] gridded ds/dx mismatch at', i, j, &
                             ': expected', yeval(j), ' got', fgrid(j,i)
                    return
                end if
            end do
        end do

        ! ds/dy = x
        dsurf = gsurf%derivative_spline(0_FP_SIZE, 1_FP_SIZE, ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_derivative_spline] gridded ds/dy failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Verify reduced order: kx unchanged, ky drops by 1
        if (dsurf%order(1) /= gsurf%order(1)) then
            print *, '[test_derivative_spline] gridded ds/dy order(1) mismatch: expected', &
                     gsurf%order(1), ' got', dsurf%order(1)
            return
        end if
        if (dsurf%order(2) /= gsurf%order(2) - 1) then
            print *, '[test_derivative_spline] gridded ds/dy order(2) mismatch: expected', &
                     gsurf%order(2)-1, ' got', dsurf%order(2)
            return
        end if

        ! Verify reduced knots: nx unchanged, ny drops by 2
        if (dsurf%knots(1) /= gsurf%knots(1)) then
            print *, '[test_derivative_spline] gridded ds/dy knots(1) mismatch: expected', &
                     gsurf%knots(1), ' got', dsurf%knots(1)
            return
        end if
        if (dsurf%knots(2) /= gsurf%knots(2) - 2) then
            print *, '[test_derivative_spline] gridded ds/dy knots(2) mismatch: expected', &
                     gsurf%knots(2)-2, ' got', dsurf%knots(2)
            return
        end if

        fgrid = dsurf%eval_ongrid(xeval, yeval, ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_derivative_spline] gridded ds/dy eval failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! fgrid(j,i) should be approximately xeval(i)
        do i = 1, 3
            do j = 1, 3
                if (abs(fgrid(j,i) - xeval(i)) > TOL) then
                    print *, '[test_derivative_spline] gridded ds/dy mismatch at', i, j, &
                             ': expected', xeval(i), ' got', fgrid(j,i)
                    return
                end if
            end do
        end do

        ! --- Scattered surface ---
        call meshgrid(xg, yg, xs, ys)
        zs = xs * ys

        ierr = surf%new_fit(xs, ys, zs, smoothing=zero)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_derivative_spline] scattered fit failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! ds/dx = y (scattered)
        dsurf_s = surf%derivative_spline(1_FP_SIZE, 0_FP_SIZE, ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_derivative_spline] scattered ds/dx failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! Verify reduced order
        if (dsurf_s%order(1) /= surf%order(1) - 1) then
            print *, '[test_derivative_spline] scattered ds/dx order(1) mismatch: expected', &
                     surf%order(1)-1, ' got', dsurf_s%order(1)
            return
        end if

        ! Evaluate scattered derivative on grid and compare with analytical ds/dx = y
        fgrid = dsurf_s%eval_ongrid(xeval, yeval, ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_derivative_spline] scattered ds/dx eval failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        do i = 1, 3
            do j = 1, 3
                if (abs(fgrid(j,i) - yeval(j)) > TOL) then
                    print *, '[test_derivative_spline] scattered ds/dx mismatch at', i, j, &
                             ': expected', yeval(j), ' got', fgrid(j,i)
                    return
                end if
            end do
        end do

        success = .true.

    end function test_derivative_spline

    !> Test scattered-point evaluation on fitpack_grid_surface
    logical function test_grid_surface_scattered_eval() result(success)

        type(fitpack_grid_surface) :: gsurf
        integer(FP_FLAG) :: ierr
        real(FP_REAL), parameter :: TOL = 1.0e-10_FP_REAL

        integer, parameter :: NX = 15, NY = 15
        real(FP_REAL) :: xg(NX), yg(NY), zg(NY,NX)
        real(FP_REAL) :: xp(5), yp(5), fp(5), exact(5)
        real(FP_REAL) :: fgrid(3,3), xeval(3), yeval(3)
        integer :: j

        success = .false.

        ! Grid data for z = x^2 + y^2 on [0,1] x [0,1]
        xg = linspace(zero, one, NX)
        yg = linspace(zero, one, NY)
        do j = 1, NX
            zg(:,j) = xg(j)**2 + yg**2
        end do

        ierr = gsurf%new_fit(xg, yg, zg, smoothing=zero)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_grid_surface_scattered_eval] fit failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! --- Scattered eval: arbitrary (x,y) pairs ---
        xp = [0.1_FP_REAL, 0.25_FP_REAL, 0.5_FP_REAL, 0.75_FP_REAL, 0.9_FP_REAL]
        yp = [0.9_FP_REAL, 0.3_FP_REAL,  0.5_FP_REAL, 0.1_FP_REAL,  0.6_FP_REAL]
        exact = xp**2 + yp**2

        fp = gsurf%eval(xp, yp, ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_grid_surface_scattered_eval] scattered eval failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        if (maxval(abs(fp - exact)) > TOL) then
            print *, '[test_grid_surface_scattered_eval] scattered eval error:', maxval(abs(fp - exact))
            return
        end if

        ! --- Single-point eval ---
        if (abs(gsurf%eval(0.3_FP_REAL, 0.7_FP_REAL) - (0.09_FP_REAL + 0.49_FP_REAL)) > TOL) then
            print *, '[test_grid_surface_scattered_eval] single-point eval error'
            return
        end if

        ! --- Gridded eval (eval_ongrid) still works ---
        xeval = linspace(0.2_FP_REAL, 0.8_FP_REAL, 3)
        yeval = linspace(0.2_FP_REAL, 0.8_FP_REAL, 3)

        fgrid = gsurf%eval_ongrid(xeval, yeval, ierr)
        if (.not.FITPACK_SUCCESS(ierr)) then
            print *, '[test_grid_surface_scattered_eval] eval_ongrid failed: ', FITPACK_MESSAGE(ierr)
            return
        end if

        ! fgrid(j,i) = xeval(i)^2 + yeval(j)^2
        do j = 1, 3
            if (maxval(abs(fgrid(j,:) - (xeval**2 + yeval(j)**2))) > TOL) then
                print *, '[test_grid_surface_scattered_eval] eval_ongrid mismatch at j=', j
                return
            end if
        end do

        success = .true.

    end function test_grid_surface_scattered_eval

    ! Derivative orders beyond the spline degree: s^(nu) vanishes identically for nu>k, so splder
    ! must return zeros instead of leaving `y` untouched behind an input-error flag.
    ! Regression test for https://github.com/scipy/scipy/pull/24076
    logical function test_derivative_order_guard() result(success)

       integer(FP_SIZE), parameter :: m = 21, k = 3
       real(FP_REAL),    parameter :: POISON = -12345.0_FP_REAL

       type(fitpack_curve) :: curve
       integer(FP_SIZE)    :: nu
       integer(FP_FLAG)    :: ierr
       real(FP_REAL)       :: x(m),y(m),xe(3),ye(3),wrk(m+k+1)

       success = .false.

       x  = linspace(zero,two*pi,m)
       y  = sin(x)
       xe = [0.5_FP_REAL,three,5.5_FP_REAL]

       ierr = curve%new_fit(x,y,order=k)
       if (.not.FITPACK_SUCCESS(ierr)) then
          print *, '[test_derivative_order_guard] fit failed: ',FITPACK_MESSAGE(ierr)
          return
       end if

       ! nu = k is still the (piecewise constant) k-th derivative
       ye = POISON
       call splder(curve%t,curve%knots,curve%c,k,k,xe,ye,size(xe,kind=FP_SIZE),OUTSIDE_EXTRAPOLATE,wrk,ierr)
       if (.not.FITPACK_SUCCESS(ierr) .or. any(equal(ye,POISON))) then
          print *, '[test_derivative_order_guard] nu=k failed, ierr=',ierr
          return
       end if

       ! nu > k: identically zero, reported as a normal return
       do nu = k+1,k+4
          ye = POISON
          call splder(curve%t,curve%knots,curve%c,k,nu,xe,ye,size(xe,kind=FP_SIZE),OUTSIDE_EXTRAPOLATE,wrk,ierr)
          if (.not.FITPACK_SUCCESS(ierr)) then
             print *, '[test_derivative_order_guard] nu=',nu,' returned ',FITPACK_MESSAGE(ierr)
             return
          end if
          if (.not.all(equal(ye,zero))) then
             print *, '[test_derivative_order_guard] nu=',nu,' did not return zeros: ',ye
             return
          end if
       end do

       ! a negative order remains an input error
       ye = POISON
       call splder(curve%t,curve%knots,curve%c,k,-1_FP_SIZE,xe,ye,size(xe,kind=FP_SIZE),OUTSIDE_EXTRAPOLATE,wrk,ierr)
       if (ierr/=FITPACK_INPUT_ERROR) then
          print *, '[test_derivative_order_guard] nu<0 not rejected, ierr=',ierr
          return
       end if

       ! same through the object interface
       ye = curve%dfdx(xe,order=k+2,ierr=ierr)
       if (.not.FITPACK_SUCCESS(ierr) .or. .not.all(equal(ye,zero))) then
          print *, '[test_derivative_order_guard] curve%dfdx(order=k+2) ierr=',ierr,' y=',ye
          return
       end if

       success = .true.

    end function test_derivative_order_guard

    ! w=0 is the documented way to exclude a data point, so `m>k` is not a sufficient data check:
    ! the fit must have at least k+1 strictly positive weights or the normal equations are singular.
    ! Regression test for https://github.com/scipy/scipy/issues/23542
    logical function test_fit_weight_guard() result(success)

       integer(FP_SIZE), parameter :: m = 12, k = 3, nest = m+k+1

       real(FP_REAL)    :: x(m),y(m),w(m),t(nest),c(nest),fp
       real(FP_REAL)    :: wrk(m*(k+1)+nest*(7+3*k))
       integer(FP_SIZE) :: iwrk(nest),n,i
       integer(FP_FLAG) :: ier

       success = .false.

       x = linspace(zero,one,m)
       y = exp(x)

       ! (a) all weights zero: rejected up front instead of returning NaN coefficients
       w = zero
       call reset()
       call curfit(IOPT_NEW_SMOOTHING,m,x,y,w,x(1),x(m),k,one,nest,n,t,c,fp,wrk,size(wrk,kind=FP_SIZE),iwrk,ier)
       if (ier/=FITPACK_INPUT_ERROR) then
          print *, '[test_fit_weight_guard] all-zero weights not rejected, ier=',ier
          return
       end if

       ! (b) exactly k positive weights: still one short of a determined system
       w = zero
       w(1:k) = one
       call reset()
       call curfit(IOPT_NEW_SMOOTHING,m,x,y,w,x(1),x(m),k,one,nest,n,t,c,fp,wrk,size(wrk,kind=FP_SIZE),iwrk,ier)
       if (ier/=FITPACK_INPUT_ERROR) then
          print *, '[test_fit_weight_guard] k positive weights not rejected, ier=',ier
          return
       end if

       ! (c) k+1 positive weights: accepted, and the coefficients must be finite
       w = zero
       w(1:k+1) = one
       call reset()
       call curfit(IOPT_NEW_SMOOTHING,m,x,y,w,x(1),x(m),k,1.0e6_FP_REAL,nest,n,t,c,fp,wrk, &
                   size(wrk,kind=FP_SIZE),iwrk,ier)
       if (.not.FITPACK_SUCCESS(ier)) then
          print *, '[test_fit_weight_guard] k+1 positive weights rejected, ier=',ier
          return
       end if
       if (.not.all(c(1:n-k-1)==c(1:n-k-1))) then
          print *, '[test_fit_weight_guard] NaN coefficients with k+1 positive weights'
          return
       end if

       success = .true.

       contains

          subroutine reset()
             n = 0; t = zero; c = zero; fp = zero; wrk = zero; iwrk = 0
          end subroutine reset

    end function test_fit_weight_guard

    ! Degrees below 1 must be rejected coherently by every fitting front end (scipy#25381 hit an
    ! internal error for k=0), and a high-variance data set must not derail the knot-count estimate
    ! (scipy#25726: the real-to-integer conversion of that estimate can overflow).
    logical function test_fit_degree_guard() result(success)

       integer(FP_SIZE), parameter :: m = 12, kmax = 5, nest = m+kmax+1
       integer(FP_DIM),  parameter :: dims = 2
       integer(FP_SIZE), parameter :: mg = 6

       real(FP_REAL)    :: x(m),y(m),w(m),t(nest),c(nest),fp
       real(FP_REAL)    :: wrk(m*(kmax+1)+nest*(8+5*kmax))
       integer(FP_SIZE) :: iwrk(nest),n,i,j,k
       integer(FP_FLAG) :: ier
       type(fitpack_curve) :: curve

       ! gridded fit: per-axis degrees
       integer(FP_SIZE) :: mgrid(dims),kgrid(dims),nestg(dims),ngrid(dims)
       real(FP_REAL)    :: xg(mg,dims),lo(dims),hi(dims),tg(mg+kmax+1,dims)
       real(FP_REAL)    :: zg(mg*mg),cg((mg+kmax+1)**2),fpg,wrkg(20000)
       integer(FP_SIZE) :: iwrkg(2000)

       success = .false.

       x = linspace(zero,one,m)
       y = exp(x)
       w = one

       ! (a) k<1 and k>5 are input errors for the scalar fitters
       do k = 0,6,6
          n = 0; t = zero; c = zero; fp = zero; wrk = zero; iwrk = 0
          call curfit(IOPT_NEW_SMOOTHING,m,x,y,w,x(1),x(m),k,one,nest,n,t,c,fp,wrk, &
                      size(wrk,kind=FP_SIZE),iwrk,ier)
          if (ier/=FITPACK_INPUT_ERROR) then
             print *, '[test_fit_degree_guard] curfit accepted k=',k,' ier=',ier
             return
          end if

          n = 0; t = zero; c = zero; fp = zero; wrk = zero; iwrk = 0
          call percur(IOPT_NEW_SMOOTHING,m,x,y,w,k,one,nest,n,t,c,fp,wrk, &
                      size(wrk,kind=FP_SIZE),iwrk,ier)
          if (ier/=FITPACK_INPUT_ERROR) then
             print *, '[test_fit_degree_guard] percur accepted k=',k,' ier=',ier
             return
          end if
       end do

       ! (b) same for the gridded front end, on every axis
       mgrid = mg
       nestg = mg+kmax+1
       do i = 1,mg
          xg(i,:) = real(i-1,FP_REAL)
       end do
       lo = xg(1,:)
       hi = xg(mg,:)
       do i = 1,mg
          do j = 1,mg
             zg((i-1)*mg+j) = xg(i,1)+xg(j,2)
          end do
       end do

       do i = 1,dims
          kgrid    = 3
          kgrid(i) = 0
          ngrid    = 0; tg = zero; cg = zero; fpg = zero
          call regrid(IOPT_NEW_SMOOTHING,dims,mgrid,xg,zg,lo,hi,kgrid,one,nestg,ngrid,tg,cg,fpg, &
                      wrkg,size(wrkg,kind=FP_SIZE),iwrkg,size(iwrkg,kind=FP_SIZE),ier)
          if (ier/=FITPACK_INPUT_ERROR) then
             print *, '[test_fit_degree_guard] regrid accepted k=0 on axis ',i,' ier=',ier
             return
          end if
       end do

       ! (c) the object interface reports the same input error
       ier = curve%new_fit(x,y,order=0_FP_SIZE)
       if (FITPACK_SUCCESS(ier)) then
          print *, '[test_fit_degree_guard] curve%new_fit accepted order=0'
          return
       end if

       ! (d) a data set spanning many orders of magnitude drives the knot-count estimate to
       !     extreme values: the fit must still terminate with finite coefficients
       y = [(ten**(2*i-m),i=1,m)]
       n = 0; t = zero; c = zero; fp = zero; wrk = zero; iwrk = 0
       call curfit(IOPT_NEW_SMOOTHING,m,x,y,w,x(1),x(m),3_FP_SIZE,smallnum10,nest,n,t,c,fp,wrk, &
                   size(wrk,kind=FP_SIZE),iwrk,ier)
       if (ier==FITPACK_INPUT_ERROR) then
          print *, '[test_fit_degree_guard] high-variance fit rejected'
          return
       end if
       if (.not.all(abs(c(1:n-4))<huge(zero))) then
          print *, '[test_fit_degree_guard] high-variance fit returned non-finite coefficients'
          return
       end if

       success = .true.

    end function test_fit_degree_guard

    ! A duplicated abscissa empties a knot span, so the reduced triangle carries a zero diagonal and
    ! the back substitution divided by it: the coefficients came back NaN behind a success flag.
    ! Regression test for https://github.com/scipy/scipy/issues/22704
    logical function test_rank_deficient_fit() result(success)

       integer(FP_SIZE), parameter :: m = 18, kmax = 2, nest = m+kmax+1
       real(FP_REAL),    parameter :: SMOOTHING = 12.0_FP_REAL

       ! the data set from the report: x = 310.10 appears twice
       real(FP_REAL), parameter :: x(m) = [ &
             20.00_FP_REAL,153.81_FP_REAL,175.57_FP_REAL,202.47_FP_REAL,237.11_FP_REAL, &
            253.61_FP_REAL,258.56_FP_REAL,273.40_FP_REAL,284.54_FP_REAL,293.61_FP_REAL, &
            298.56_FP_REAL,301.86_FP_REAL,305.57_FP_REAL,307.22_FP_REAL,308.45_FP_REAL, &
            310.10_FP_REAL,310.10_FP_REAL,310.50_FP_REAL]
       real(FP_REAL), parameter :: y(m) = [ &
            53.00_FP_REAL,49.50_FP_REAL,48.60_FP_REAL,46.80_FP_REAL,43.20_FP_REAL, &
            40.32_FP_REAL,39.60_FP_REAL,36.00_FP_REAL,32.40_FP_REAL,28.80_FP_REAL, &
            25.20_FP_REAL,21.60_FP_REAL,18.00_FP_REAL,14.40_FP_REAL,10.80_FP_REAL, &
             7.20_FP_REAL, 3.60_FP_REAL, 0.00_FP_REAL]

       real(FP_REAL)    :: w(m),xs(m),t(nest),c(nest),fp
       real(FP_REAL)    :: wrk(m*(kmax+1)+nest*(7+3*kmax))
       integer(FP_SIZE) :: iwrk(nest),n,k,nc
       integer(FP_FLAG) :: ier

       success = .false.
       w = 1.38723_FP_REAL

       do k = 1,kmax

          n = 0; t = zero; c = zero; fp = zero; wrk = zero; iwrk = 0
          call curfit(IOPT_NEW_SMOOTHING,m,x,y,w,x(1),x(m),k,SMOOTHING,nest,n,t,c,fp,wrk, &
                      size(wrk,kind=FP_SIZE),iwrk,ier)

          ! the singular system must be reported, not returned as a successful fit
          if (ier/=FITPACK_S_TOO_SMALL) then
             print *, '[test_rank_deficient_fit] k=',k,' returned ',FITPACK_MESSAGE(ier), &
                      ' instead of a rank-deficiency error'
             return
          end if

          nc = max(n-k-1,1_FP_SIZE)
          if (.not.all(c(1:nc)==c(1:nc))) then
             print *, '[test_rank_deficient_fit] k=',k,' returned NaN coefficients'
             return
          end if
          if (.not.all(abs(c(1:nc))<=1000*maxval(abs(y)))) then
             print *, '[test_rank_deficient_fit] k=',k,' coefficients blew up: ',maxval(abs(c(1:nc)))
             return
          end if

       end do

       ! control: the same data with the duplicate nudged apart fits normally
       xs = x
       xs(17:18) = xs(17:18)+one
       do k = 1,kmax
          n = 0; t = zero; c = zero; fp = zero; wrk = zero; iwrk = 0
          call curfit(IOPT_NEW_SMOOTHING,m,xs,y,w,xs(1),xs(m),k,SMOOTHING,nest,n,t,c,fp,wrk, &
                      size(wrk,kind=FP_SIZE),iwrk,ier)
          if (.not.FITPACK_SUCCESS(ier)) then
             print *, '[test_rank_deficient_fit] control fit k=',k,' failed: ',FITPACK_MESSAGE(ier)
             return
          end if
       end do

       success = .true.

    end function test_rank_deficient_fit

    ! splev and splder apply one out-of-support rule: for each e they accept, zero, clamp or reject
    ! the same points with the same flag, and splder(nu=0) is splev.
    ! Regression test for https://github.com/perazz/fitpack/issues/74
    logical function test_outside_support() result(success)

       integer(FP_SIZE), parameter :: k = 3, npts = 9

       real(FP_REAL), allocatable :: t(:),c(:),wrk(:)
       real(FP_REAL)    :: x(npts),ys(1),yd(1),yend(1),tb,te
       integer(FP_SIZE) :: i,ip,nu,n
       integer(FP_FLAG) :: e,expected,ies,ied,iee
       logical          :: outside,long

       success = .false.

       knot_vectors: do i = 1, 2
          long = i==2
          t    = eval_test_knots(long)
          n    = size(t)
          if (long .and. n-2*k-2<=8) then
             print *, '[test_outside_support] the long knot vector has only ',n-2*k-2,' intervals'
             return
          end if
          c   = [(sin(1.3_FP_REAL*ip),ip=1,n)]
          wrk = [(zero,ip=1,n)]
          tb  = t(k+1)
          te  = t(n-k)

          ! far left, left, just left, left end, inside, on a triple knot, right end, just right, far right
          x  = [tb-1.0e3_FP_REAL,tb-half,nearest(tb,-one),tb,1.7_FP_REAL,two,te,nearest(te,one),te+1.0e3_FP_REAL]

          do e = OUTSIDE_EXTRAPOLATE, OUTSIDE_NEAREST_BND
             do ip = 1, npts
                outside  = x(ip)<tb .or. x(ip)>te
                expected = merge(FITPACK_INVALID_RANGE,FITPACK_OK,outside .and. e==OUTSIDE_NOT_ALLOWED)

                call splev(t,n,c,k,x(ip:ip),ys,1,e,ies)
                if (ies/=expected) then
                   print *, '[test_outside_support] n=',n,' splev e=',e,' x=',x(ip),' ier=',ies,' expected ',expected
                   return
                end if

                do nu = 0, k
                   call splder(t,n,c,k,nu,x(ip:ip),yd,1,e,wrk,ied)
                   if (ied/=ies) then
                      print *, '[test_outside_support] n=',n,' splder e=',e,' nu=',nu,' x=',x(ip),' ier=',ied,' splev ier=',ies
                      return
                   end if
                   if (ied/=FITPACK_OK) cycle

                   if (nu==0 .and. .not.all(yd==ys)) then
                      print *, '[test_outside_support] n=',n,' e=',e,' x=',x(ip),' splder(nu=0)=',yd,' splev=',ys
                      return
                   end if

                   if (.not.outside) cycle
                   select case (e)
                      case (OUTSIDE_ZERO)
                         if (.not.all(yd==zero)) then
                            print *, '[test_outside_support] n=',n,' e=1 nu=',nu,' x=',x(ip),' not zeroed: ',yd
                            return
                         end if
                      case (OUTSIDE_NEAREST_BND)
                         call splder(t,n,c,k,nu,[merge(tb,te,x(ip)<tb)],yend,1,e,wrk,iee)
                         if (iee/=FITPACK_OK .or. .not.all(yd==yend)) then
                            print *, '[test_outside_support] n=',n,' e=3 nu=',nu,' x=',x(ip),' y=',yd,' at the end: ',yend
                            return
                         end if
                   end select
                end do
             end do
          end do
       end do knot_vectors

       success = .true.

    end function test_outside_support

    ! A default curve clamps outside its support, so dfdx there is dfdx at the nearest end; a curve
    ! that rejects outside points reports FITPACK_INVALID_RANGE from dfdx.
    ! Regression test for https://github.com/perazz/fitpack/issues/74
    logical function test_dfdx_outside_support() result(success)

       integer(FP_SIZE), parameter :: m = 21, k = 3

       type(fitpack_curve) :: curve
       integer(FP_FLAG)    :: ierr
       integer             :: order
       real(FP_REAL)       :: x(m),y(m),tb,te,xl(3),xr(3),dl(3),dr(3),db,de

       success = .false.

       x = linspace(zero,two*pi,m)
       y = sin(x)

       ierr = curve%new_fit(x,y,order=k)
       if (.not.FITPACK_SUCCESS(ierr)) then
          print *, '[test_dfdx_outside_support] fit failed: ',FITPACK_MESSAGE(ierr)
          return
       end if
       if (curve%bc/=OUTSIDE_NEAREST_BND) then
          print *, '[test_dfdx_outside_support] default bc is ',curve%bc
          return
       end if

       tb = curve%t(k+1)
       te = curve%t(curve%knots-k)
       xl = [nearest(tb,-one),tb-one,tb-1.0e3_FP_REAL]
       xr = [nearest(te,one),te+one,te+1.0e3_FP_REAL]

       do order = 1, k
          db = curve%dfdx(tb,order=order,ierr=ierr)
          if (.not.FITPACK_SUCCESS(ierr)) exit
          de = curve%dfdx(te,order=order,ierr=ierr)
          if (.not.FITPACK_SUCCESS(ierr)) exit
          dl = curve%dfdx(xl,order=order,ierr=ierr)
          if (.not.FITPACK_SUCCESS(ierr)) exit
          dr = curve%dfdx(xr,order=order,ierr=ierr)
          if (.not.FITPACK_SUCCESS(ierr)) exit
          if (.not.(all(dl==db) .and. all(dr==de))) then
             print *, '[test_dfdx_outside_support] order=',order,' left ',dl,' vs ',db,' right ',dr,' vs ',de
             return
          end if
       end do
       if (.not.FITPACK_SUCCESS(ierr)) then
          print *, '[test_dfdx_outside_support] dfdx failed: ',FITPACK_MESSAGE(ierr)
          return
       end if

       curve%bc = OUTSIDE_NOT_ALLOWED
       dl = curve%dfdx(xl,order=1,ierr=ierr)
       if (ierr/=FITPACK_INVALID_RANGE) then
          print *, '[test_dfdx_outside_support] bc=OUTSIDE_NOT_ALLOWED returned ',FITPACK_MESSAGE(ierr)
          return
       end if

       success = .true.

    end function test_dfdx_outside_support

    ! splev and splder start each knot search from the previous point's interval: the same points,
    ! sorted or shuffled, must give the same values bit for bit, also on and between repeated knots.
    ! The long knot vector makes the shuffled searches take the binary path, forward and backward.
    logical function test_eval_order_independent() result(success)

       integer(FP_SIZE), parameter :: k = 3, npts = 43

       real(FP_REAL), allocatable :: t(:),c(:),wrk(:)
       real(FP_REAL)    :: x(npts),xp(npts),ys(npts),yp(npts)
       integer(FP_SIZE) :: i,p(npts),nu,n
       integer(FP_FLAG) :: e,ies,iep
       logical          :: long

       success = .false.

       ! sorted from -0.6 to 3.6 in steps of 0.1: hits every knot exactly, and both sides outside
       x  = [(real(i-7,FP_REAL)/ten,i=1,npts)]
       p  = [(1+mod(17*(i-1),npts),i=1,npts)]
       xp = x(p)

       knot_vectors: do i = 1, 2
          long = i==2
          t    = eval_test_knots(long)
          n    = size(t)
          if (long .and. n-2*k-2<=8) then
             print *, '[test_eval_order_independent] the long knot vector has only ',n-2*k-2,' intervals'
             return
          end if
          c   = [(sin(1.3_FP_REAL*nu),nu=1,n)]
          wrk = [(zero,nu=1,n)]

          do e = OUTSIDE_EXTRAPOLATE, OUTSIDE_NEAREST_BND
             call splev(t,n,c,k,x,ys,npts,e,ies)
             call splev(t,n,c,k,xp,yp,npts,e,iep)
             if (ies/=iep) then
                print *, '[test_eval_order_independent] n=',n,' splev e=',e,' ier sorted ',ies,' shuffled ',iep
                return
             end if
             if (ies==FITPACK_OK) then
                if (.not.all(yp==ys(p))) then
                   print *, '[test_eval_order_independent] n=',n,' splev e=',e,' values differ'
                   return
                end if
             end if

             do nu = 0, k
                call splder(t,n,c,k,nu,x,ys,npts,e,wrk,ies)
                call splder(t,n,c,k,nu,xp,yp,npts,e,wrk,iep)
                if (ies/=iep) then
                   print *, '[test_eval_order_independent] n=',n,' splder e=',e,' nu=',nu,' ier sorted ',ies,' shuffled ',iep
                   return
                end if
                if (ies==FITPACK_OK) then
                   if (.not.all(yp==ys(p))) then
                      print *, '[test_eval_order_independent] n=',n,' splder e=',e,' nu=',nu,' values differ'
                      return
                   end if
                end if
             end do
          end do
       end do knot_vectors

       success = .true.

    end function test_eval_order_independent

    ! A scattered surface fit sizes its knot space from the number of points, and grows it as needed.
    logical function test_surface_knot_space() result(success)

       integer, parameter :: m = 400
       real(FP_REAL), parameter :: s = 1.0e-2_FP_REAL

       type(fitpack_surface) :: surf,wide
       real(FP_REAL)    :: x(m),y(m),z(m)
       integer          :: i,k,first_nest(2)
       integer(FP_FLAG) :: ierr

       success = .false.

       ! Points spread evenly over the unit square
       x = [(modulo(i*0.7548776662466927_FP_REAL,one),i=1,m)]
       y = [(modulo(i*0.5698402909980532_FP_REAL,one),i=1,m)]
       z = sin(3*x)*cos(2*y)

       ! Every order fits the same points
       do k = 1, 5
          call surf%new_points(x,y,z)
          ierr = surf%fit(smoothing=s,order=k)
          if (.not.FITPACK_SUCCESS(ierr) .or. surf%fp>1.01_FP_REAL*s) then
             print *, '[test_surface_knot_space] order ',k,': ierr=',ierr,' fp=',surf%fp
             return
          end if
       end do

       ! A short wave needs more knots than the first estimate
       z = sin(40*x)
       call surf%new_points(x,y,z)
       first_nest = surf%nest
       ierr = surf%fit(smoothing=1.0e-4_FP_REAL)
       if (.not.FITPACK_SUCCESS(ierr) .or. all(surf%knots<first_nest)) then
          print *, '[test_surface_knot_space] wave: ierr=',ierr,' knots=',surf%knots,' first space=',first_nest
          return
       end if

       ! The spline does not depend on the space at the start, in a new and in a continued fit
       call wide%new_points(x,y,z)
       wide%nest = 5*first_nest
       ierr = wide%fit(smoothing=1.0e-4_FP_REAL)
       if (.not.same_surface(surf,wide)) then
          print *, '[test_surface_knot_space] the fit depends on the knot space'
          return
       end if

       call surf%new_points(x,y,z)
       ierr = surf%fit(smoothing=one)
       ierr = surf%fit(smoothing=1.0e-4_FP_REAL,keep_knots=.true.)
       call wide%new_points(x,y,z)
       wide%nest = 5*first_nest
       ierr = wide%fit(smoothing=one)
       ierr = wide%fit(smoothing=1.0e-4_FP_REAL,keep_knots=.true.)
       if (.not.same_surface(surf,wide)) then
          print *, '[test_surface_knot_space] the continued fit depends on the knot space'
          return
       end if

       ! A continued fit of a lower order starts again from the polynomial, also when it needs more
       ! space: the first pass has replaced fp0 of the previous fit in the workspace
       z = x**3
       call surf%new_points(x,y,z)
       ierr = surf%fit(smoothing=1.0e-3_FP_REAL,order=5)
       first_nest = surf%nest
       ierr = surf%fit(smoothing=1.0e-5_FP_REAL,order=1,keep_knots=.true.)
       if (.not.FITPACK_SUCCESS(ierr) .or. all(surf%nest==first_nest) .or. surf%fp>1.01e-5_FP_REAL) then
          print *, '[test_surface_knot_space] lower order: ierr=',ierr,' knots=',surf%knots,' fp=',surf%fp
          return
       end if

       ! A workspace above the largest integer is an error
       z = sin(40*x)
       call surf%new_points(x,y,z)
       ierr = surf%fit(smoothing=one)
       surf%nest = 2*m
       ierr = surf%fit(smoothing=one)
       if (ierr/=FITPACK_INSUFFICIENT_STORAGE) then
          print *, '[test_surface_knot_space] workspace overflow: ierr=',ierr
          return
       end if

       success = .true.

       contains

          pure logical function same_surface(a,b) result(same)
             type(fitpack_surface), intent(in) :: a,b
             integer :: nc
             same = all(a%knots==b%knots) .and. a%fp==b%fp
             if (.not.same) return
             nc   = product(a%knots-a%order-1)
             same = all(a%t(:a%knots(1),1)==b%t(:a%knots(1),1)) .and. &
                    all(a%t(:a%knots(2),2)==b%t(:a%knots(2),2)) .and. all(a%c(:nc)==b%c(:nc))
          end function same_surface

    end function test_surface_knot_space

    ! A workspace grows from its real size, also when the stored length is smaller
    logical function test_grow_workspace() result(success)

       integer, parameter :: n = 10

       real(FP_REAL),    allocatable :: work(:)
       integer(FP_SIZE), allocatable :: iwork(:)
       integer(FP_SIZE) :: lwork,liwork,want
       integer          :: i,stat(2)

       success = .false.

       allocate(work(n),source=[(real(i,FP_REAL),i=1,n)])
       allocate(iwork(n),source=[(int(i,FP_SIZE),i=1,n)])

       do want = n/2, 2*n, n/2
          stat   = -1
          lwork  = 1
          liwork = 1
          if (want<=n) then
             call grow_workspace(work,lwork,want)
             call grow_workspace(iwork,liwork,want)
             stat = 0
          else
             call grow_workspace(work,lwork,want,stat(1))
             call grow_workspace(iwork,liwork,want,stat(2))
          end if
          if (any(stat/=0) .or. lwork/=max(want,n) .or. liwork/=max(want,n) &
                           .or. size(work)/=lwork  .or. size(iwork)/=liwork) then
             print *, '[test_grow_workspace] want=',want,' stat=',stat,' lengths=',lwork,liwork, &
                      ' sizes=',size(work),size(iwork)
             return
          end if
          if (any(work(:n)/=[(real(i,FP_REAL),i=1,n)]) .or. any(work(n+1:)/=zero) .or. &
              any(iwork(:n)/=[(i,i=1,n)])              .or. any(iwork(n+1:)/=0)) then
             print *, '[test_grow_workspace] want=',want,' contents ',work,iwork
             return
          end if
       end do

       ! An array that is not there, with a stored length
       deallocate(work)
       lwork = n
       call grow_workspace(work,lwork,2)
       success = allocated(work) .and. lwork==2
       if (success) success = size(work)==2
       if (.not.success) print *, '[test_grow_workspace] not allocated: length=',lwork

    end function test_grow_workspace

    ! Evaluate every surface type on grids much finer than the data
    logical function test_fine_grid_evaluation() result(success)

       integer, parameter :: m = 15, nu = 9, nv = 12, ms = 60, mf = 200, ml = 5000
       real(FP_REAL), parameter :: tol = 1.0e-13_FP_REAL

       type(fitpack_surface)            :: surf,again
       type(fitpack_grid_surface)       :: grid,grid_again
       type(fitpack_grid_polar)         :: polar
       type(fitpack_grid_sphere)        :: sphere
       type(fitpack_sphere)             :: points
       type(fitpack_parametric_surface) :: par

       real(FP_REAL)    :: x(m),z(m,m),xs(m*m),ys(m*m),u(nu),v(nv),f(nv,nu),p(m,m,2)
       real(FP_REAL)    :: th(ms),ph(ms),a(mf),b(mf),fine(mf,mf),fine2(mf,mf,2),one_point(2)
       real(FP_REAL)    :: long(ml),line(1,ml)
       integer          :: i,j
       integer(FP_FLAG) :: ierr(2)

       success = .false.

       x  = [(real(i-1,FP_REAL)/(m-1),i=1,m)]
       a  = [(real(i-1,FP_REAL)/(mf-1),i=1,mf)]
       z  = reshape([((sin(6*x(i))*cos(5*x(j)),j=1,m),i=1,m)],[m,m])
       xs = reshape(spread(x,1,m),[m*m])
       ys = reshape(spread(x,2,m),[m*m])

       ! Data on a grid. The evaluation leaves the state of the fit alone, so a fit that continues
       ! from its knots does not see it.
       ierr(1)    = grid%new_fit(x,x,z,smoothing=1.0e-3_FP_REAL)
       grid_again = grid
       fine = grid%eval_ongrid(a,a,ierr(2))
       if (.not.passed('grid surface',ierr(1:2),abs(fine(37,171)-grid%eval(a(171),a(37))))) return
       ierr(1) = grid%fit(one,keep_knots=.true.)
       ierr(2) = grid_again%fit(one,keep_knots=.true.)
       if (.not.passed('grid surface, continued',ierr(1:2),abs(grid%fp-grid_again%fp))) return

       ! Scattered points
       ierr(1) = surf%new_fit(xs,ys,reshape(z,[m*m]),smoothing=1.0e-3_FP_REAL)
       again   = surf
       long    = [(real(i-1,FP_REAL)/(ml-1),i=1,ml)]
       line    = surf%eval_ongrid(long,[half],ierr(2))
       if (.not.passed('surface',ierr(1:2),abs(line(1,411)-surf%eval(long(411),half)))) return
       ierr(1) = surf%fit(one,keep_knots=.true.)
       ierr(2) = again%fit(one,keep_knots=.true.)
       if (.not.passed('surface, continued',ierr(1:2),abs(surf%fp-again%fp))) return

       ! Data on a polar grid
       u = [(real(i,FP_REAL)/nu,i=1,nu)]
       v = [(-pi+(j-1)*pi2/nv,j=1,nv)]
       f = reshape([((one+u(i)**2*cos(2*v(j)),j=1,nv),i=1,nu)],[nv,nu])
       polar = fitpack_grid_polar(u,v,one,f,one,ierr(1))
       b     = -pi+pi2*a
       fine  = polar%eval(a,b,ierr(2))
       if (.not.passed('grid polar',ierr(1:2),abs(fine(37,171)-polar%eval(a(171),b(37))))) return

       ! Data on a sphere grid
       u = [(pi*i/(nu+1),i=1,nu)]
       f = reshape([((one+sin(u(i))**2*cos(2*v(j)),j=1,nv),i=1,nu)],[nv,nu])
       sphere = fitpack_grid_sphere(u,v,f,ierr(1))
       fine   = sphere%eval(pi*a,b,ierr(2))
       if (.not.passed('grid sphere',ierr(1:2),abs(fine(37,171)-sphere%eval(pi*a(171),b(37))))) return

       ! Scattered points on the sphere
       th = [(acos(one-2*(i-half)/ms),i=1,ms)]
       ph = [(modulo(i*2.399963229728653_FP_REAL,pi2),i=1,ms)]
       ierr(1) = points%new_fit(th,ph,one+cos(th),smoothing=0.1_FP_REAL)
       line    = points%eval(pi*long,[one],ierr(2))
       if (.not.passed('sphere',ierr(1:2),abs(line(1,411)-points%eval(pi*long(411),one)))) return

       ! Parametric surface
       p(:,:,1) = z
       p(:,:,2) = transpose(z)
       par       = fitpack_parametric_surface(x,x,p,ierr=ierr(1))
       fine2     = par%eval(a,a,ierr(2))
       one_point = par%eval(a(171),a(37))
       if (.not.passed('parametric surface',ierr(1:2),maxval(abs(fine2(37,171,:)-one_point)))) return

       success = .true.

       contains

          logical function passed(what,ierr,error)
             character(*),     intent(in) :: what
             integer(FP_FLAG), intent(in) :: ierr(:)
             real(FP_REAL),    intent(in) :: error
             passed = all(FITPACK_SUCCESS(ierr)) .and. error<=tol
             if (.not.passed) print *, '[test_fine_grid_evaluation] ',what,': ierr=',ierr,' error=',error
          end function passed

    end function test_fine_grid_evaluation

    ! Data that do not match the second axis of a grid leave the object empty, and an empty object has
    ! no fit
    logical function test_grid_shape_mismatch() result(success)

       integer, parameter :: nu = 9, nv = 12

       type(fitpack_grid_surface) :: grid
       type(fitpack_grid_polar)   :: polar
       type(fitpack_grid_sphere)  :: sphere

       real(FP_REAL)    :: u(nu),v(nv),t(nu),z(nv,nu+1)
       integer          :: i,j,columns
       integer(FP_FLAG) :: ierr(4)

       success = .false.

       u = [(real(i,FP_REAL)/nu,i=1,nu)]
       v = [(-pi+(j-1)*pi2/nv,j=1,nv)]
       t = pi*nu/(nu+one)*u
       z = reshape([((one+(real(i,FP_REAL)/nu)**2*cos(2*v(j)),j=1,nv),i=1,nu+1)],[nv,nu+1])

       ! No data yet
       ierr(1:3) = [int(grid%fit(),FP_FLAG),int(polar%fit(),FP_FLAG),int(sphere%fit(),FP_FLAG)]
       if (any(ierr(1:3)/=FITPACK_INPUT_ERROR)) then
          print *, '[test_grid_shape_mismatch] no data: ierr=',ierr(1:3)
          return
       end if

       ! One column less, the right shape, one column more
       do columns = nu-1, nu+1

          ierr(1) = grid%new_fit(u,v,z(:,:columns))
          ierr(2) = grid%fit(one)
          ierr(3) = grid%least_squares()
          ierr(4) = grid%interpolate()
          if (.not.passed('grid surface',allocated(grid%z))) return

          ierr(1) = polar%new_fit(u,v,one,z(:,:columns))
          ierr(2) = polar%fit(one)
          ierr(3) = polar%least_squares()
          ierr(4) = polar%interpolate()
          if (.not.passed('grid polar',allocated(polar%z))) return

          ierr(1) = sphere%new_fit(t,v,z(:,:columns))
          ierr(2) = sphere%fit(one)
          ierr(3) = sphere%least_squares()
          ierr(4) = sphere%interpolate()
          if (.not.passed('grid sphere',allocated(sphere%z))) return

       end do

       success = .true.

       contains

          logical function passed(what,has_data)
             character(*), intent(in) :: what
             logical, intent(in) :: has_data
             if (columns==nu) then
                passed = has_data .and. all(FITPACK_SUCCESS(ierr))
             else
                passed = .not.has_data .and. all(ierr==FITPACK_INPUT_ERROR)
             end if
             if (.not.passed) print *, '[test_grid_shape_mismatch] ',what,', ',columns,' columns for ',nu, &
                                       ' points: ierr=',ierr,' data=',has_data
          end function passed

    end function test_grid_shape_mismatch

    ! A least-squares fit on the present knots does not depend on the smoothing parameter
    logical function test_least_squares_one_pass() result(success)

       integer, parameter :: m = 15, ms = 100
       real(FP_REAL), parameter :: s = 5.0e+2_FP_REAL
       real(FP_REAL), parameter :: smooth(2) = [2.0e+3_FP_REAL,one]

       type(fitpack_curve)              :: curve
       type(fitpack_parametric_curve)   :: pcurve
       type(fitpack_surface)            :: surf
       type(fitpack_grid_surface)       :: grid
       type(fitpack_gridded_spline)     :: nd
       type(fitpack_polar)              :: disk
       type(fitpack_grid_polar)         :: grid_disk
       type(fitpack_sphere)             :: ball
       type(fitpack_grid_sphere)        :: grid_ball
       type(fitpack_parametric_surface) :: psurf

       real(FP_REAL)    :: x(m),u(m),v(m),z(m,m),p(m,m,1),r(ms),a(ms),q(ms),fp(2,10)
       integer(FP_FLAG) :: ierr(2,10)
       integer          :: i,j

       success = .false.

       x = [(real(i-1,FP_REAL)/(m-1),i=1,m)]
       z = reshape([((40*sin(6*x(i))*cos(5*x(j)),j=1,m),i=1,m)],[m,m])
       p(:,:,1) = z

       ! Scattered points of the unit disk; their polar angles also cover the sphere
       r = [(sqrt((i-half)/ms),i=1,ms)]
       a = [(modulo(i*2.399963229728653_FP_REAL,pi2),i=1,ms)]
       q = 40*r**2*sin(3*a)*cos(4*r)

       ierr(1,1) = curve%new_fit(x,z(1,:),smoothing=s)
       ierr(1,2) = pcurve%new_fit(z(1:2,:),smoothing=s)
       ierr(1,3) = surf%new_fit([spread(x,1,m)],[spread(x,2,m)],[z],smoothing=s)
       ierr(1,4) = grid%new_fit(x,x,z,smoothing=s)
       ierr(1,5) = nd%new_fit(spread(x,2,2),z,smoothing=s)
       ierr(1,6) = disk%new_fit(r*cos(a),r*sin(a),q,unit_disk,smoothing=s)
       u         = [(real(i,FP_REAL)/m,i=1,m)]
       v         = [(-pi+(j-1)*pi2/m,j=1,m)]
       ierr(1,7) = grid_disk%new_fit(u,v,one,reshape([((40*u(i)**2*cos(2*v(j)),j=1,m),i=1,m)],[m,m]),smoothing=s)
       ierr(1,8) = ball%new_fit(acos(one-2*r**2),a,q,smoothing=s)
       u         = [(pi*i/(m+1),i=1,m)]
       ierr(1,9) = grid_ball%new_fit(u,v,reshape([((40*sin(u(i))**2*cos(2*v(j)),j=1,m),i=1,m)],[m,m]),smoothing=s)
       ierr(1,10) = psurf%new_fit(x,x,p,smoothing=s)

       if (.not.all(FITPACK_SUCCESS(ierr(1,:)))) then
          print *, '[test_least_squares_one_pass] fit: ierr=',ierr(1,:)
          return
       end if

       do i = 1, 2
          curve%smoothing     = smooth(i)
          pcurve%smoothing    = smooth(i)
          surf%smoothing      = smooth(i)
          grid%smoothing      = smooth(i)
          nd%smoothing        = smooth(i)
          disk%smoothing      = smooth(i)
          grid_disk%smoothing = smooth(i)
          ball%smoothing      = smooth(i)
          grid_ball%smoothing = smooth(i)
          psurf%smoothing     = smooth(i)
          ierr(i,:) = [curve%least_squares(),pcurve%least_squares(),surf%least_squares(),grid%least_squares(), &
                       nd%least_squares(),disk%least_squares(),grid_disk%least_squares(),ball%least_squares(), &
                       grid_ball%least_squares(),psurf%least_squares()]
          fp(i,:)   = [curve%mse(),pcurve%mse(),surf%mse(),grid%mse(),nd%mse(),disk%mse(),grid_disk%mse(), &
                       ball%mse(),grid_ball%mse(),psurf%mse()]
       end do

       ! The pole derivatives of the spherical grid start from the last pass: equal up to rounding
       success = all(FITPACK_SUCCESS(ierr)) .and. all(abs(fp(1,:)-fp(2,:))<=1.0e-10_FP_REAL*fp(2,:))
       if (.not.success) then
          print *, '[test_least_squares_one_pass] ierr  =',ierr
          print *, '[test_least_squares_one_pass] fp(1) =',fp(1,:)
          print *, '[test_least_squares_one_pass] fp(2) =',fp(2,:)
       end if

       contains

          pure real(FP_REAL) function unit_disk(v)
             real(FP_REAL), intent(in) :: v
             unit_disk = one
          end function unit_disk

    end function test_least_squares_one_pass

    ! The boundary function of a polar surface does not travel in a communication buffer
    logical function test_polar_comm_boundary() result(success)

        integer, parameter :: m = 200
        type(fitpack_polar) :: sent,received
        real(FP_REAL), allocatable :: buffer(:)
        real(FP_REAL) :: x(m),y(m),z(m),u,v,value
        integer(FP_FLAG) :: ierr
        integer :: i

        ! Points on a spiral cover the unit disk
        do i=1,m
            u = sqrt((i-half)/m)
            v = 2.4_FP_REAL*i
            x(i) = u*cos(v)
            y(i) = u*sin(v)
        end do
        z = x**2+y

        success = FITPACK_SUCCESS(sent%new_fit(x,y,z,unit_circle,smoothing=0.1_FP_REAL))
        if (.not.success) then
            print *, '[test_polar_comm_boundary] first fit failed'
            return
        end if

        allocate(buffer(sent%comm_size()))
        call sent%comm_pack(buffer)
        call received%comm_expand(buffer)

        ! Without a boundary: an error, and no value
        value = received%eval(half,fourth,ierr)
        success = ierr==FITPACK_INPUT_ERROR .and. value/=value
        ierr = received%fit(smoothing=0.05_FP_REAL)
        success = success .and. ierr==FITPACK_INPUT_ERROR
        if (.not.success) then
            print *, '[test_polar_comm_boundary] no error without a boundary function, ierr=',ierr
            return
        end if

        ! With the boundary, the received surface is the one sent
        received%rad => unit_circle
        success = equal(received%eval(half,fourth,ierr),sent%eval(half,fourth))
        ierr    = received%fit(smoothing=0.05_FP_REAL)
        success = success .and. ierr==sent%fit(smoothing=0.05_FP_REAL) .and. equal(received%fp,sent%fp)
        if (.not.success) print *, '[test_polar_comm_boundary] received surface differs, ierr=',ierr

        contains

           pure real(FP_REAL) function unit_circle(theta)
              real(FP_REAL), intent(in) :: theta
              unit_circle = one
           end function unit_circle

    end function test_polar_comm_boundary

    ! Fourier coefficients of a cubic, against the power series of the exact integrals
    logical function test_fourier_precision() result(success)

        integer, parameter :: nw = 200
        integer, parameter :: m(2) = [12,33]
        type(fitpack_curve) :: curve
        real(FP_REAL), allocatable :: x(:)
        real(FP_REAL), dimension(nw) :: w,sine,cosine,exact_sine,exact_cosine
        real(FP_REAL) :: term,error
        integer(FP_FLAG) :: ierr
        integer :: i,j,n

        error = zero

        ! x**3*sin(w*x) and x**3*cos(w*x) over [0,1]
        w = [(0.02_FP_REAL*i,i=1,nw)]
        exact_sine   = zero
        exact_cosine = zero
        do i=1,nw
            term = one
            do n=0,40,2
                exact_cosine(i) = exact_cosine(i)+term/(n+4)
                term            = term*w(i)/(n+1)
                exact_sine(i)   = exact_sine(i)+term/(n+5)
                term            = -term*w(i)/(n+2)
            end do
        end do

        do j=1,size(m)
            x    = [(real(i,FP_REAL)/(m(j)-1),i=0,m(j)-1)]
            ierr = curve%new_fit(x,x**3,smoothing=zero)
            success = FITPACK_SUCCESS(ierr)
            if (success) call curve%fourier_coefficients(w,sine,cosine,ierr)
            success = success .and. FITPACK_SUCCESS(ierr)
            if (success) then
                error   = max(maxval(abs(sine-exact_sine)),maxval(abs(cosine-exact_cosine)))
                success = error<=1.0e-12_FP_REAL
            end if
            if (.not.success) then
                print *, '[test_fourier_precision] points=',m(j),' ierr=',ierr,' error=',error
                return
            end if
        end do

    end function test_fourier_precision

    ! The boundary knots of a periodic direction repeat the knots at the other end, one period away,
    ! also when there are less than three interior knots
    logical function test_periodic_end_knots() result(success)

       integer, parameter       :: mu = 13, mv = 15, nest = 30, lwrk = 10000, kwrk = 200
       real(FP_REAL), parameter :: unset(2) = [zero,-40.0_FP_REAL]

       real(FP_REAL)    :: u(mu),v(mv),torus(mv,mu,3),disk(mv-1,mu-2)
       real(FP_REAL)    :: tu(nest),tv(nest),c(3*nest*nest),wrk(lwrk),fp
       integer(FP_SIZE) :: n,nu,nv,iwrk(kwrk)
       integer(FP_FLAG) :: ierr
       integer          :: i,j

       success = .false.

       u = [(pi2*(i-1)/(mu-1),i=1,mu)]
       v = [(-pi+pi2*(j-1)/(mv-1),j=1,mv)]
       torus = reshape([((3+cos(v))*cos(u(i)),i=1,mu),((3+cos(v))*sin(u(i)),i=1,mu),(sin(v),i=1,mu)],[mv,mu,3])
       disk  = reshape([(one+(half*i/mu)**2*cos(v(:mv-1)),i=1,mu-2)],[mv-1,mu-2])

       do i=1,size(unset)

          ! A large smoothing factor: no interior knot
          tu = unset(i)
          tv = unset(i)
          call parsur(IOPT_NEW_SMOOTHING,[1,1],3,mu,u,mv,v,[torus],1.0e6_FP_REAL,nest,nest, &
                      nu,tu,nv,tv,c,fp,wrk,lwrk,iwrk,kwrk,ierr)
          if (.not.(passed('parsur, u',8,nu,tu) .and. passed('parsur, v',8,nv,tv))) return

          tv = unset(i)
          call pogrid([IOPT_NEW_SMOOTHING,0,0],[-1,0],mu-2,half*u(2:mu-1)/pi,mv-1,v,[disk],one,one,1.0e6_FP_REAL, &
                      nest,nest,nu,tu,nv,tv,c,fp,wrk,lwrk,iwrk,kwrk,ierr)
          if (.not.passed('pogrid',8,nv,tv)) return

          ! Given knots
          do n=8,11
             nu = n
             nv = n
             tu = unset(i)
             tv = unset(i)
             tu(5:n-4) = [(pi2*(j-4)/(n-7),j=5,n-4)]
             tv(5:n-4) = [(-pi+pi2*(j-4)/(n-7),j=5,n-4)]
             call parsur(IOPT_NEW_LEASTSQUARES,[1,1],3,mu,u,mv,v,[torus],zero,nest,nest, &
                         nu,tu,nv,tv,c,fp,wrk,lwrk,iwrk,kwrk,ierr)
             if (.not.(passed('parsur, given u',n,nu,tu) .and. passed('parsur, given v',n,nv,tv))) return
          end do

       end do

       success = .true.

       contains

          logical function passed(what,expected,n,t)
             character(*), intent(in) :: what
             integer(FP_SIZE), intent(in) :: expected,n
             real(FP_REAL), intent(in) :: t(:)
             passed = FITPACK_SUCCESS(ierr) .and. n==expected
             if (passed) passed = all(abs(t(n-6:n)-t(1:7)-pi2)<=1.0e-12_FP_REAL)
             if (.not.passed) print *, '[test_periodic_end_knots] ',what,': ierr=',ierr,' knots=',t(1:n)
          end function passed

    end function test_periodic_end_knots
    ! A least-squares fit on a grid refuses a wrong number of knots in each direction, also when the
    ! knots of the other direction are right
    logical function test_grid_knot_counts() result(success)

       integer, parameter          :: m = 9, nest = 14, lwrk = 5000, kwrk = 200
       integer(FP_SIZE), parameter :: right = 8, wrong(3) = [7,0,nest+1]

       real(FP_REAL)    :: x(m,2),z(m,m),tx(nest),ty(nest),t(nest,2),c(nest*nest),wrk(lwrk),fp
       integer(FP_SIZE) :: n(2),iwrk(kwrk)
       integer(FP_FLAG) :: ierr
       integer          :: i,j,dir

       x = spread([(real(i-1,FP_REAL)/(m-1),i=1,m)],2,2)
       z = reshape([((x(i,1)*x(j,2),j=1,m),i=1,m)],[m,m])

       n = right
       call fit_grids()
       if (.not.success) return

       do dir=1,2
          do i=1,size(wrong)
             n      = right
             n(dir) = wrong(i)
             call fit_grids()
             if (.not.success) return
          end do
       end do

       contains

          subroutine fit_grids()
             call parsur(IOPT_NEW_LEASTSQUARES,[0,0],1,m,x(:,1),m,x(:,2),[z],zero,nest,nest, &
                         n(1),tx,n(2),ty,c,fp,wrk,lwrk,iwrk,kwrk,ierr)
             success = expected('parsur')
             if (.not.success) return
             call regrid(IOPT_NEW_LEASTSQUARES,2,[m,m],x,[z],[zero,zero],[one,one],[3,3],zero,[nest,nest], &
                         n,t,c,fp,wrk,lwrk,iwrk,kwrk,ierr)
             success = expected('regrid')
          end subroutine fit_grids

          logical function expected(what)
             character(*), intent(in) :: what
             if (all(n==right)) then
                expected = FITPACK_SUCCESS(ierr)
             else
                expected = ierr==FITPACK_INPUT_ERROR
             end if
             if (.not.expected) print *, '[test_grid_knot_counts] ',what,': knots=',n,' ierr=',ierr
          end function expected

    end function test_grid_knot_counts

    ! A continued fit of data on a polar or sphere grid keeps the knots of the last fit: here it takes
    ! the same path as a new fit with the same smoothing, so both give the same spline.
    logical function test_continued_pole_fit() result(success)

       integer, parameter       :: mu = 11, mv = 14, nest = 30, lwrk = 5000, kwrk = 200
       real(FP_REAL), parameter :: s(3) = [0.2_FP_REAL,0.05_FP_REAL,zero]

       ! Three fits in turn: other data with another pole value and flag, the continued fit, the new
       ! fit. The first one replaces what the last new fit left in memory.
       real(FP_REAL), parameter :: side(0:2) = [-one,one,one]

       type(fitpack_grid_polar)  :: disk(0:2)
       type(fitpack_grid_sphere) :: ball(0:2)

       real(FP_REAL)    :: u(mu),v(mv),z(mv,mu,2),zfit(mv,mu),pole(2),fp(0:2)
       real(FP_REAL)    :: tu(nest,0:2),tv(nest,0:2),c(nest*nest,0:2),wrk(lwrk,0:2)
       integer(FP_SIZE) :: nu(0:2),nv(0:2),iwrk(kwrk,0:2),iopt(3)
       integer(FP_FLAG) :: ierr(0:2)
       integer          :: i,j,order,flag,flags(0:2),step,new

       success = .false.

       u = [(pi*i/(mu+1),i=1,mu)]
       v = [(-pi+(j-1)*pi2/mv,j=1,mv)]

       ! Data with errors: disk of unit radius (1 at the origin), sphere (2/5.1 and 2/3.1 at the poles)
       do i=1,mu
          z(:,i,1) = one+(u(i)/pi)**2*cos(v)
          z(:,i,2) = two/(4.1_FP_REAL+cos(3*u(i))+3*cos(2*v+fourth*u(i))*sin(u(i))**2)
          do j=1,mv
             z(j,i,:) = z(j,i,:)+0.02_FP_REAL*sin(real(37*i*j,FP_REAL))
          end do
       end do

       ! The core routines: continuity order and data flag (none, a value, an exact value) at the poles
       do order=0,1
          do flag=-1,1

             flags = [merge(flag+1,-1,flag<1),flag,flag]

             pole = one
             do step=1,size(s)
                do new=0,2
                   iopt = [merge(1,0,step>1 .and. new==1),order,0]
                   call pogrid(iopt,[flags(new),0],mu,u/pi,mv,v,[side(new)*z(:,:,1)],side(new)*pole(1),one, &
                               s(step),nest,nest, &
                               nu(new),tu(:,new),nv(new),tv(:,new),c(:,new),fp(new),wrk(:,new),lwrk, &
                               iwrk(:,new),kwrk,ierr(new))
                end do
                if (.not.passed('pogrid',s(step),same_spline())) return
                if (flag==1) then
                   if (.not.passed('pogrid, origin',s(step),abs(c(1,1)-one))) return
                end if
             end do

             pole = [two/5.1_FP_REAL,two/3.1_FP_REAL]
             do step=1,size(s)
                do new=0,2
                   iopt = [merge(1,0,step>1 .and. new==1),order,order]
                   call spgrid(iopt,[flags(new),0,flags(new),0],mu,u,mv,v,[side(new)*z(:,:,2)], &
                               side(new)*pole(1),side(new)*pole(2),s(step),nest,nest, &
                               nu(new),tu(:,new),nv(new),tv(:,new),c(:,new),fp(new),wrk(:,new),lwrk, &
                               iwrk(:,new),kwrk,ierr(new))
                end do
                if (.not.passed('spgrid',s(step),same_spline())) return
                if (flag==1) then
                   if (.not.passed('spgrid, poles',s(step), &
                                   max(abs(c(1,1)-pole(1)),abs(c((nu(1)-4)*(nv(1)-4),1)-pole(2))))) return
                end if
             end do

          end do
       end do

       ! The classes, without data at the poles
       do new=0,2
          call disk(new)%new_points(u/pi,v,one,side(new)*z(:,:,1))
          call ball(new)%new_points(u,v,side(new)*z(:,:,2))
       end do
       call disk(0)%set_origin_BC(z0=-one)
       call ball(0)%BC_north_pole(z0=-pole(1))
       call ball(0)%BC_south_pole(z0=-pole(2))

       do step=1,size(s)

          do new=0,2
             ierr(new) = disk(new)%fit(s(step),keep_knots=step>1 .and. new==1)
             fp(new)   = disk(new)%mse()
          end do
          zfit = disk(1)%eval(u/pi,v)
          if (.not.passed('disk, misfit',s(step),abs(sum((zfit-z(:,:,1))**2)-fp(1)))) return
          if (.not.passed('disk',s(step),maxval(abs(zfit-disk(2)%eval(u/pi,v))))) return
          if (.not.passed('disk, origin',s(step),abs(disk(1)%eval(zero,zero)-disk(2)%eval(zero,zero)))) return

          do new=0,2
             ierr(new) = ball(new)%fit(s(step),keep_knots=step>1 .and. new==1)
             fp(new)   = ball(new)%mse()
          end do
          zfit = ball(1)%eval(u,v)
          if (.not.passed('ball, misfit',s(step),abs(sum((zfit-z(:,:,2))**2)-fp(1)))) return
          if (.not.passed('ball',s(step),maxval(abs(zfit-ball(2)%eval(u,v))))) return
          if (.not.passed('ball, poles',s(step),maxval(abs(ball(1)%eval([zero,pi],v)-ball(2)%eval([zero,pi],v))))) return

       end do

       success = .true.

       contains

          ! Largest difference between the coefficients of the two fits; huge if their knots differ, or
          ! if there are no interior knots to continue with
          real(FP_REAL) function same_spline() result(difference)
             difference = huge(zero)
             if (nu(1)/=nu(2) .or. nv(1)/=nv(2) .or. nu(1)+nv(1)<=16) return
             difference = max(maxval(abs(tu(:nu(1),1)-tu(:nu(1),2))), &
                              maxval(abs(tv(:nv(1),1)-tv(:nv(1),2))), &
                              maxval(abs(c(:(nu(1)-4)*(nv(1)-4),1)-c(:(nu(1)-4)*(nv(1)-4),2))))
          end function same_spline

          ! The two fits agree, and their misfit is the smoothing factor
          logical function passed(what,smoothing,difference)
             character(*), intent(in) :: what
             real(FP_REAL), intent(in) :: smoothing,difference
             passed = all(FITPACK_SUCCESS(ierr(1:2))) .and. difference<=1.0e-9_FP_REAL &
                      .and. all(abs(fp(1:2)-smoothing)<=0.001_FP_REAL*smoothing+1.0e-20_FP_REAL)
             if (.not.passed) print *, '[test_continued_pole_fit] ',what,' s=',smoothing,' ierr=',ierr(1:2), &
                                       ' difference=',difference,' fp=',fp(1:2)
          end function passed

    end function test_continued_pole_fit

    ! A least-squares fit of data on a polar or sphere grid uses the data flag of the poles, and does
    ! not depend on what the workspace contains
    logical function test_least_squares_pole_flags() result(success)

       integer, parameter          :: mu = 12, mv = 14, nest = 30, lwrk = 5000, kwrk = 200
       integer(FP_SIZE), parameter :: work(2) = [0,7]
       real(FP_REAL), parameter    :: pole = 1.1_FP_REAL

       real(FP_REAL)    :: u(mu),v(mv),z(mv,mu),tu(nest),tv(nest),c(nest*nest),wrk(lwrk),fp(2,2),at_pole(3,2,-1:1)
       integer(FP_SIZE) :: nu,nv,iwrk(kwrk)
       integer(FP_FLAG) :: ierr(2,2)
       integer          :: i,j,flag

       success = .false.

       u = [(real(i,FP_REAL)/(mu+1),i=1,mu)]
       v = [(-pi+(j-1)*pi2/mv,j=1,mv)]
       z = reshape([((one+u(i)**2*cos(v(j))+0.02_FP_REAL*sin(real(37*i*j,FP_REAL)),j=1,mv),i=1,mu)],[mv,mu])

       ! No data at the poles, a value, an exact value
       do flag=-1,1

          do i=1,2
             nu = 10
             nv = 11
             tu(5:6) = [0.4_FP_REAL,0.7_FP_REAL]
             tv(5:7) = [-half*pi,zero,half*pi]
             wrk  = zero
             iwrk = work(i)
             call pogrid([IOPT_NEW_LEASTSQUARES,0,0],[flag,0],mu,u,mv,v,[z],pole,one,zero,nest,nest, &
                         nu,tu,nv,tv,c,fp(i,1),wrk,lwrk,iwrk,kwrk,ierr(i,1))
             at_pole(1,i,flag) = c(1)

             tu(5:6) = pi*tu(5:6)
             wrk  = zero
             iwrk = work(i)
             call spgrid([IOPT_NEW_LEASTSQUARES,0,0],[flag,0,flag,0],mu,pi*u,mv,v,[z],pole,pole,zero,nest,nest, &
                         nu,tu,nv,tv,c,fp(i,2),wrk,lwrk,iwrk,kwrk,ierr(i,2))
             at_pole(2:3,i,flag) = [c(1),c((nu-4)*(nv-4))]
          end do

          success = all(FITPACK_SUCCESS(ierr)) .and. all(abs(fp(1,:)-fp(2,:))<=1.0e-12_FP_REAL) &
                    .and. all(abs(at_pole(:,1,flag)-at_pole(:,2,flag))<=1.0e-12_FP_REAL)
          if (.not.success) then
             print *, '[test_least_squares_pole_flags] flag=',flag,' ierr=',ierr,' fp=',fp,' poles=',at_pole(:,:,flag)
             return
          end if

       end do

       ! The data are close to 1 at the poles: the value 1.1 there draws the spline, the exact value sets it
       success = all(at_pole(:,:,0)>at_pole(:,:,-1)+0.01_FP_REAL) .and. all(at_pole(:,:,0)<pole-0.01_FP_REAL) &
                 .and. all(abs(at_pole(:,:,1)-pole)<=1.0e-12_FP_REAL)
       if (.not.success) print *, '[test_least_squares_pole_flags] poles=',at_pole

    end function test_least_squares_pole_flags
    ! The polar and sphere grid classes pass the pole values of the caller to the fit. The value of one
    ! pole of the sphere leaves the settings of the other pole as they are, in both call orders.
    logical function test_grid_class_pole_values() result(success)

       integer, parameter       :: mu = 11, mv = 14
       real(FP_REAL), parameter :: at_pole(2) = [3.2_FP_REAL,-1.7_FP_REAL]

       type(fitpack_grid_polar)  :: disk
       type(fitpack_grid_sphere) :: ball

       real(FP_REAL)    :: u(mu),v(mv),z(mv,mu),found(2),free
       integer(FP_FLAG) :: ierr
       integer          :: i,j,first

       success = .false.

       ! Data close to 3 at the origin or north pole, to -1.5 at the south pole
       u = [(pi*i/(mu+1),i=1,mu)]
       v = [(-pi+(j-1)*pi2/mv,j=1,mv)]
       z = reshape([((0.75_FP_REAL+2.25_FP_REAL*cos(u(i))+0.2_FP_REAL*sin(u(i))**2*cos(v(j)),j=1,mv),i=1,mu)],[mv,mu])

       ! A value at the origin that is a data point draws the spline towards it
       ierr  = disk%new_fit(u/pi,v,one,z,smoothing=0.01_FP_REAL)
       free  = disk%eval(zero,zero)
       if (.not.passed('disk, no value',free,3.0_FP_REAL,0.1_FP_REAL)) return
       ierr  = disk%new_fit(u/pi,v,one,z,at_pole(1),smoothing=0.01_FP_REAL)
       found = disk%eval(zero,zero)
       if (.not.passed('disk, data value',found(1),half*(free+at_pole(1)),half*(at_pole(1)-free))) return

       ! An exact value is reproduced
       call disk%set_origin_BC(at_pole(1),exact=.true.,differentiable=.true.)
       ierr = disk%fit(0.01_FP_REAL)
       if (.not.passed('disk, exact value',disk%eval(zero,zero),at_pole(1),1.0e-10_FP_REAL)) return

       do first=1,2

          call ball%new_points(u,v,z)
          call set_pole(first,zero_grad=.false.)
          call set_pole(3-first)

          success = all(ball%pole_present) .and. all(ball%pole_exct) .and. all(ball%pole_continuity==1) &
                    .and. (ball%pole_zero_grad(first) .neqv. ball%pole_zero_grad(3-first))
          if (.not.success) then
             print *, '[test_grid_class_pole_values] first pole=',first,' present=',ball%pole_present, &
                      ' exact=',ball%pole_exct,' order=',ball%pole_continuity,' zero gradient=',ball%pole_zero_grad
             return
          end if

          ierr  = ball%fit(0.01_FP_REAL)
          found = [ball%eval(zero,zero),ball%eval(pi,zero)]
          do i=1,2
             success = passed('ball, exact value',found(i),at_pole(i),1.0e-10_FP_REAL)
             if (.not.success) return
          end do

       end do

       contains

          subroutine set_pole(pole,zero_grad)
             integer, intent(in) :: pole
             logical, optional, intent(in) :: zero_grad
             if (pole==1) then
                call ball%BC_north_pole(at_pole(1),exact=.true.,differentiable=.true.,zero_grad=zero_grad)
             else
                call ball%BC_south_pole(at_pole(2),exact=.true.,differentiable=.true.,zero_grad=zero_grad)
             end if
          end subroutine set_pole

          logical function passed(what,value,expected,tolerance)
             character(*), intent(in) :: what
             real(FP_REAL), intent(in) :: value,expected,tolerance
             passed = FITPACK_SUCCESS(ierr) .and. abs(value-expected)<=tolerance
             if (.not.passed) print *, '[test_grid_class_pole_values] ',what,': ierr=',ierr,' value=',value, &
                                       ' expected=',expected
          end function passed

    end function test_grid_class_pole_values

    ! The misfit of a gridded fit with data values at the origin or at the poles includes theirs, as in
    ! the sum that the smoothing factor bounds
    logical function test_pole_residuals() result(success)

       integer, parameter       :: mu = 11, mv = 14, nest = 30, lwrk = 5000, kwrk = 200
       real(FP_REAL), parameter :: s(4) = [1.0e3_FP_REAL,2.0_FP_REAL,0.2_FP_REAL,0.05_FP_REAL]

       real(FP_REAL)    :: u(mu),v(mv),z(mv,mu),pole(2),fp
       real(FP_REAL)    :: tu(nest),tv(nest),c(nest*nest),wrk(lwrk)
       integer(FP_SIZE) :: nu,nv,iwrk(kwrk),iopt(3)
       integer(FP_FLAG) :: ierr
       integer          :: i,j,order,step,north,south

       success = .false.

       u = [(pi*i/(mu+1),i=1,mu)]
       v = [(-pi+(j-1)*pi2/mv,j=1,mv)]

       ! The values at the poles are far from the data around them
       pole = [3.2_FP_REAL,-1.7_FP_REAL]
       z    = reshape([((0.75_FP_REAL+2.25_FP_REAL*cos(u(i))+0.2_FP_REAL*sin(u(i))**2*cos(v(j)) &
                         +0.02_FP_REAL*sin(real(37*i*j,FP_REAL)),j=1,mv),i=1,mu)],[mv,mu])

       do order=0,1

          ! Smoothing fits, then a least-squares fit on the knots of the last one
          do step=1,size(s)+1

             iopt = [merge(0,-1,step<=size(s)),order,0]
             call pogrid(iopt,[0,0],mu,u/pi,mv,v,[z],pole(1),one,s(min(step,size(s))),nest,nest, &
                         nu,tu,nv,tv,c,fp,wrk,lwrk,iwrk,kwrk,ierr)
             if (.not.passed('pogrid',one/pi,[.true.,.false.])) return

          end do

          do north=-1,0
             do south=-1,0
                do step=1,size(s)+1

                   iopt = [merge(0,-1,step<=size(s)),order,order]
                   call spgrid(iopt,[north,0,south,0],mu,u,mv,v,[z],pole(1),pole(2),s(min(step,size(s))),nest,nest, &
                               nu,tu,nv,tv,c,fp,wrk,lwrk,iwrk,kwrk,ierr)
                   if (.not.passed('spgrid',one,[north,south]==0)) return

                end do
             end do
          end do

       end do

       success = .true.

       contains

          ! The returned misfit is the sum over the grid and over the poles with a data value, and it
          ! meets the smoothing factor
          logical function passed(what,scale,at_pole)
             character(*), intent(in) :: what
             real(FP_REAL), intent(in) :: scale
             logical, intent(in) :: at_pole(2)
             real(FP_REAL)    :: fit(mv,mu),ends(1,2),sq,wk(8*(mu+mv))
             integer(FP_SIZE) :: iw(mu+mv)
             integer(FP_FLAG) :: ier(2)

             call bispev(tu,nu,tv,nv,c,3,3,u*scale,mu,v,mv,fit,wk,size(wk),iw,size(iw),ier(1))
             call bispev(tu,nu,tv,nv,c,3,3,[zero,pi*scale],2,v,1,ends,wk,size(wk),iw,size(iw),ier(2))
             sq = sum((fit-z)**2)+sum((ends(1,:)-pole)**2,mask=at_pole)

             passed = FITPACK_SUCCESS(ierr) .and. all(FITPACK_SUCCESS(ier)) .and. abs(fp-sq)<=1.0e-9_FP_REAL*(one+sq)
             if (step<=size(s)) passed = passed .and. fp<=1.001_FP_REAL*s(step)
             if (.not.passed) print *, '[test_pole_residuals] ',what,' iopt=',iopt,' values at the poles=',at_pole, &
                                       ' s=',s(min(step,size(s))),' ierr=',ierr,ier,' fp=',fp,' sum=',sq
          end function passed

    end function test_pole_residuals

    ! A refused least-squares fit leaves the next fit as it would be without it
    logical function test_refused_least_squares() result(success)

       integer, parameter       :: m = 12, ms = 200
       real(FP_REAL), parameter :: s = 0.5_FP_REAL

       type(fitpack_curve)              :: curve(0:1)
       type(fitpack_parametric_curve)   :: pcurve(0:1)
       type(fitpack_surface)            :: surf(0:1)
       type(fitpack_grid_surface)       :: grid(0:1)
       type(fitpack_gridded_spline)     :: nd(0:1)
       type(fitpack_polar)              :: disk(0:1)
       type(fitpack_grid_polar)         :: grid_disk(0:1)
       type(fitpack_sphere)             :: ball(0:1)
       type(fitpack_grid_sphere)        :: grid_ball(0:1)
       type(fitpack_parametric_surface) :: psurf(0:1)

       real(FP_REAL)    :: x(m),u(m),v(m),z(m,m),r(ms),a(ms),fp(10,0:1)
       integer(FP_FLAG) :: ierr(10,0:1),refused(10)
       integer          :: i,j

       x = linspace(zero,one,m)
       v = [(-pi+(j-1)*pi2/m,j=1,m)]
       u = [(pi*i/(m+1),i=1,m)]
       z = reshape([((sin(6*x(i))*cos(5*x(j)),j=1,m),i=1,m)],[m,m])
       r = [(sqrt((i-half)/ms),i=1,ms)]
       a = [(modulo(i*2.399963229728653_FP_REAL,pi2),i=1,ms)]

       do i=0,1

          call curve(i)%new_points(x,z(1,:))
          call pcurve(i)%new_points(z(1:2,:))
          call surf(i)%new_points([spread(x,1,m)],[spread(x,2,m)],[z])
          call grid(i)%new_points(x,x,z)
          call nd(i)%new_points(spread(x,2,2),z)
          call disk(i)%new_points(r*cos(a),r*sin(a),r**2*sin(3*a),unit_disk)
          call grid_disk(i)%new_points(u/pi,v,one,spread(cos(2*v),2,m)*spread(u**2,1,m)/pi**2)
          call ball(i)%new_points(acos(one-2*r**2),a,r**2*sin(3*a))
          call grid_ball(i)%new_points(u,v,spread(cos(2*v),2,m)*spread(sin(u)**2,1,m))
          call psurf(i)%new_points(x,x,reshape(z,[m,m,1]))

          ! There are no knots yet
          if (i==1) then
             refused(1)  = curve(i)%least_squares()
             refused(2)  = pcurve(i)%least_squares()
             refused(3)  = surf(i)%least_squares()
             refused(4)  = grid(i)%least_squares()
             refused(5)  = nd(i)%least_squares()
             refused(6)  = disk(i)%least_squares()
             refused(7)  = grid_disk(i)%least_squares()
             refused(8)  = ball(i)%least_squares()
             refused(9)  = grid_ball(i)%least_squares()
             refused(10) = psurf(i)%least_squares()
          end if

          ierr(1,i)  = curve(i)%fit(s);     fp(1,i)  = curve(i)%mse()
          ierr(2,i)  = pcurve(i)%fit(s);    fp(2,i)  = pcurve(i)%mse()
          ierr(3,i)  = surf(i)%fit(s);      fp(3,i)  = surf(i)%mse()
          ierr(4,i)  = grid(i)%fit(s);      fp(4,i)  = grid(i)%mse()
          ierr(5,i)  = nd(i)%fit(s);        fp(5,i)  = nd(i)%mse()
          ierr(6,i)  = disk(i)%fit(s);      fp(6,i)  = disk(i)%mse()
          ierr(7,i)  = grid_disk(i)%fit(s); fp(7,i)  = grid_disk(i)%mse()
          ierr(8,i)  = ball(i)%fit(s);      fp(8,i)  = ball(i)%mse()
          ierr(9,i)  = grid_ball(i)%fit(s); fp(9,i)  = grid_ball(i)%mse()
          ierr(10,i) = psurf(i)%fit(s);     fp(10,i) = psurf(i)%mse()

       end do

       success = all(refused==FITPACK_INPUT_ERROR) .and. all(FITPACK_SUCCESS(ierr)) &
                 .and. all(abs(fp(:,0)-fp(:,1))<=zero)
       if (.not.success) then
          print *, '[test_refused_least_squares] refused =',refused
          print *, '[test_refused_least_squares] ierr    =',ierr
          print *, '[test_refused_least_squares] fp      =',fp
       end if

       contains

          pure real(FP_REAL) function unit_disk(v)
             real(FP_REAL), intent(in) :: v
             unit_disk = one
          end function unit_disk

    end function test_refused_least_squares

    ! An evaluation between two fits does not change the continued fit
    logical function test_evaluation_keeps_fit_state() result(success)

       integer, parameter       :: m = 14, me = 60
       real(FP_REAL), parameter :: s(2) = [2.0_FP_REAL,0.02_FP_REAL]

       type(fitpack_surface)            :: surf(0:4)
       type(fitpack_grid_surface)       :: grid(0:4)
       type(fitpack_gridded_spline)     :: nd(0:4)
       type(fitpack_parametric_surface) :: psurf(0:4)

       real(FP_REAL)    :: x(m),xe(me),z(m,m),fp(4,0:4),f1(me),f2(me,me),f3(me,me,1)
       integer(FP_FLAG) :: ierr(4,0:4)
       integer          :: i,j,step

       x  = linspace(zero,one,m)
       xe = linspace(zero,one,me)
       z  = reshape([((sin(8*x(i))*cos(5*x(j)),j=1,m),i=1,m)],[m,m])

       do i=0,4

          call surf(i)%new_points([spread(x,1,m)],[spread(x,2,m)],[z])
          call grid(i)%new_points(x,x,z)
          call nd(i)%new_points(spread(x,2,2),z)
          call psurf(i)%new_points(x,x,reshape(z,[m,m,1]))

          do step=1,2

             ierr(1,i) = surf(i)%fit(s(step),keep_knots=step>1)
             ierr(2,i) = grid(i)%fit(s(step),keep_knots=step>1)
             ierr(3,i) = nd(i)%fit(s(step))
             ierr(4,i) = psurf(i)%fit(s(step),keep_knots=step>1)

             ! Evaluate on more points than the data have, in one way per object; none for object 0
             select case (i)
                case (1)
                   f2 = surf(i)%dfdx_ongrid(xe,xe,1,0)
                   f2 = grid(i)%dfdx_ongrid(xe,xe,1,0)
                   f2 = reshape(nd(i)%dfdx_ongrid(spread(xe,2,2),[me,me],[1,0]),[me,me])
                   f3 = psurf(i)%eval(xe,xe)
                case (2)
                   f1 = surf(i)%dfdx(xe,xe,1,0)
                   f1 = grid(i)%dfdx(xe,xe,1,0)
                   f1 = nd(i)%dfdx(spread(xe,1,2),[1,0])
                case (3)
                   f2 = surf(i)%eval_ongrid(xe,xe)
                   f2 = grid(i)%eval_ongrid(xe,xe)
                   f2 = reshape(nd(i)%eval_ongrid(spread(xe,2,2),[me,me]),[me,me])
                case (4)
                   f1 = surf(i)%eval(xe,xe)
                   f1 = grid(i)%eval(xe,xe)
                   f1 = nd(i)%eval(spread(xe,1,2))
             end select

          end do

          fp(1,i) = surf(i)%mse()
          fp(2,i) = grid(i)%mse()
          fp(3,i) = nd(i)%mse()
          fp(4,i) = psurf(i)%mse()

       end do

       success = all(FITPACK_SUCCESS(ierr)) .and. all(abs(fp-spread(fp(:,0),2,5))<=zero)
       do i=1,4
          success = success .and. all(surf(i)%knots==surf(0)%knots) .and. all(grid(i)%knots==grid(0)%knots) &
                            .and. all(nd(i)%knots==nd(0)%knots)     .and. all(psurf(i)%knots==psurf(0)%knots)
       end do
       if (.not.success) then
          print *, '[test_evaluation_keeps_fit_state] ierr =',ierr
          do i=0,4
             print *, '[test_evaluation_keeps_fit_state] fp   =',fp(:,i),surf(i)%knots(1:2),grid(i)%knots(1:2), &
                      nd(i)%knots(1:2),psurf(i)%knots(1:2)
          end do
       end if

    end function test_evaluation_keeps_fit_state

    ! surfit asks for the workspace that its documentation gives, and stays inside it
    logical function test_surfit_workspace() result(success)

       integer, parameter       :: m = 2000
       real(FP_REAL), parameter :: s = 2.8_FP_REAL,guard = -12345.0_FP_REAL

       ! Orders and knot spaces: the second and the fourth case are the others with x and y interchanged
       integer, parameter :: order(2,4) = reshape([3,3, 3,3, 5,1, 1,5],[2,4])
       integer, parameter :: nest (2,4) = reshape([40,16, 16,40, 36,8, 8,36],[2,4])

       real(FP_REAL)    :: xy(m,2),z(m),w(m),fp,t(40,2)
       real(FP_REAL), allocatable :: c(:),wrk1(:),wrk2(:)
       integer(FP_SIZE), allocatable :: iwrk(:)
       integer(FP_FLAG) :: ierr,refused
       integer(FP_SIZE) :: n(2)
       logical          :: ok
       integer          :: i,ic,u,v,km,ne,bx,by,b1,b2,lwrk1,lwrk2,kwrk

       success = .true.
       xy(:,1) = [(modulo(i*0.618033988749895_FP_REAL,one),i=1,m)]
       xy(:,2) = [((i-half)/m,i=1,m)]
       z       = sin(30*xy(:,1))*(1+abs(2*xy(:,2)-0.7_FP_REAL))
       w       = one

       do ic=1,4

          ! The sizes in the documentation of surfit
          associate(kx=>order(1,ic),ky=>order(2,ic),nxest=>nest(1,ic),nyest=>nest(2,ic))
             u  = nxest-kx-1
             v  = nyest-ky-1
             km = max(kx,ky)+1
             ne = max(nxest,nyest)
             bx = kx*v+ky+1
             by = ky*u+kx+1
             b1 = min(bx,by)
             b2 = merge(b1+v-ky,b1+u-kx,bx<=by)
             lwrk1 = u*v*(2+b1+b2)+2*(u+v+km*(m+ne)+ne-kx-ky)+b2+1
             lwrk2 = u*v*(b2+1)+b2
             kwrk  = m+(nxest-2*kx-1)*(nyest-2*ky-1)
          end associate

          allocate(c(u*v),wrk1(lwrk1+1),wrk2(lwrk2),iwrk(kwrk))
          wrk1 = guard

          call fit_with(lwrk1-1,refused)
          ok = refused==FITPACK_INPUT_ERROR .and. all(equal(wrk1,guard))

          call fit_with(lwrk1,ierr)
          ok = ok .and. ierr==FITPACK_OK .and. abs(fp-s)<=0.001_FP_REAL*s .and. equal(wrk1(lwrk1+1),guard)
          success = success .and. ok

          if (.not.ok) &
          print *, '[test_surfit_workspace] orders =',order(:,ic),' knots =',n,' refused =',refused, &
                   ' ierr =',ierr,' fp =',fp,' guard =',wrk1(lwrk1+1)

          deallocate(c,wrk1,wrk2,iwrk)

          ! Next: the same data, or the same data with x and y interchanged
          xy = xy(:,[2,1])

       end do

       contains

          subroutine fit_with(lwork,ier)
             integer,          intent(in)  :: lwork
             integer(FP_FLAG), intent(out) :: ier
             n  = 0
             fp = zero
             t  = zero
             call surfit(IOPT_NEW_SMOOTHING,m,xy(:,1),xy(:,2),z,w,zero,one,zero,one,order(1,ic),order(2,ic),s, &
                         nest(1,ic),nest(2,ic),size(t,1),epsilon(zero),n(1),t(:,1),n(2),t(:,2),c,fp, &
                         wrk1,lwork,wrk2,lwrk2,iwrk,kwrk,ier)
          end subroutine fit_with

    end function test_surfit_workspace

    ! Cubic knots on [0,3] for the splev/splder tests. The short vector has 7 intervals, so every
    ! knot search takes the linear path; the long one (step 0.1, a double knot at 1 and a triple
    ! knot at 2) has 32, so a search across more than 8 intervals takes the binary path.
    pure function eval_test_knots(long) result(t)
       logical, intent(in) :: long
       real(FP_REAL), allocatable :: t(:)

       integer :: j

       if (long) then
          t = [zero,zero,zero,zero,(real(j,FP_REAL)/ten,j=1,10),one,(real(j,FP_REAL)/ten,j=11,20),two,two, &
               (real(j,FP_REAL)/ten,j=21,29),three,three,three,three]
       else
          t = [zero,zero,zero,zero,half,1.2_FP_REAL,1.2_FP_REAL,two,two,two,2.6_FP_REAL,three,three,three,three]
       end if

    end function eval_test_knots

    ! The three conditions at each end give the splines of the netlib cubspl (PPPACK, C. de Boor). The
    ! reference values are the slopes c(2,:) that cubspl returns for these data. It was compiled in double
    ! precision, called with ibcbeg = l, ibcend = r, and the derivatives LEFT(l) and RIGHT(r). The data and
    ! the slopes at the data points determine a spline that has no other knots.
    logical function test_end_conditions() result(success)

       real(FP_REAL), parameter :: LEFT(0:2)  = [0.0_FP_REAL, 1.5_FP_REAL,-3.0_FP_REAL]
       real(FP_REAL), parameter :: RIGHT(0:2) = [0.0_FP_REAL,-2.0_FP_REAL, 4.0_FP_REAL]

       ! slopes(point,l,r)
       real(FP_REAL), parameter :: SLOPES2(2,0:2,0:2) = reshape([real(FP_REAL) :: &
          0.5,0.5, 1.5,-0.5, 3.5,-2.5, 3.0,-2.0, 1.5,-2.0, 3.25,-2.0, -3.5,4.5, 1.5,2.0, &
          1.1666666666666667E+00_FP_REAL,2.1666666666666665E+00_FP_REAL],[2,3,3])
       real(FP_REAL), parameter :: SLOPES3(3,0:2,0:2) = reshape([ &
          3.3333333333333326E+00_FP_REAL, 6.6666666666666696E-01_FP_REAL,-4.6666666666666670E+00_FP_REAL, &
          1.5000000000000000E+00_FP_REAL, 1.8888888888888886E+00_FP_REAL,-8.3333333333333321E+00_FP_REAL, &
          3.4583333333333335E+00_FP_REAL, 5.8333333333333326E-01_FP_REAL,-4.4166666666666661E+00_FP_REAL, &
          4.6666666666666661E+00_FP_REAL,-2.2222222222222202E-01_FP_REAL,-2.0000000000000000E+00_FP_REAL, &
          1.5000000000000000E+00_FP_REAL, 8.3333333333333337E-01_FP_REAL,-2.0000000000000000E+00_FP_REAL, &
          3.7000000000000002E+00_FP_REAL, 1.0000000000000001E-01_FP_REAL,-2.0000000000000000E+00_FP_REAL, &
          5.3333333333333321E+00_FP_REAL,-6.6666666666666641E-01_FP_REAL,-6.6666666666666685E-01_FP_REAL, &
          1.5000000000000000E+00_FP_REAL, 7.2727272727272718E-01_FP_REAL,-1.3636363636363638E+00_FP_REAL, &
          3.8055555555555554E+00_FP_REAL,-1.1111111111111112E-01_FP_REAL,-9.4444444444444442E-01_FP_REAL],[3,3,3])
       real(FP_REAL), parameter :: SLOPES7(7,0:2,0:2) = reshape([ &
          1.1038792720816689E+01_FP_REAL,-4.5684864624944517E+00_FP_REAL,-2.3139369729249890E+00_FP_REAL, &
          2.2169551708832671E+00_FP_REAL,-1.8472259209942301E+00_FP_REAL, 3.6494451841988464E+00_FP_REAL, &
          8.5881935197514423E+00_FP_REAL, &
          1.5000000000000000E+00_FP_REAL,-2.7440976163450621E+00_FP_REAL,-3.0177071509648128E+00_FP_REAL, &
          2.3739500567536891E+00_FP_REAL,-1.9013620885357549E+00_FP_REAL, 3.6602724177071506E+00_FP_REAL, &
          8.5746594778660619E+00_FP_REAL, &
          3.8464386570442421E+00_FP_REAL,-3.1928773140884843E+00_FP_REAL,-2.8445873862566677E+00_FP_REAL, &
          2.3353310323187948E+00_FP_REAL,-1.8880451835582055E+00_FP_REAL, 3.6576090367116421E+00_FP_REAL, &
          8.5779887041104477E+00_FP_REAL, &
          1.0955802307859786E+01_FP_REAL,-4.5408229915088176E+00_FP_REAL,-2.3554321794034405E+00_FP_REAL, &
          2.4659264097539739E+00_FP_REAL,-2.6494665795776182E+00_FP_REAL, 7.9649466579577624E+00_FP_REAL, &
         -2.0000000000000000E+00_FP_REAL, &
          1.5000000000000000E+00_FP_REAL,-2.7323218262806237E+00_FP_REAL,-3.0530345211581289E+00_FP_REAL, &
          2.6212416481069045E+00_FP_REAL,-2.7021158129175946E+00_FP_REAL, 7.9702115812917596E+00_FP_REAL, &
         -2.0000000000000000E+00_FP_REAL, &
          3.8399261197475756E+00_FP_REAL,-3.1798522394951516E+00_FP_REAL,-2.8804063413883330E+00_FP_REAL, &
          2.5828074495921189E+00_FP_REAL,-2.6890872710481761E+00_FP_REAL, 7.9689087271048180E+00_FP_REAL, &
         -2.0000000000000000E+00_FP_REAL, &
          1.1029805851791084E+01_FP_REAL,-4.5654908394859168E+00_FP_REAL,-2.3184304074377908E+00_FP_REAL, &
          2.2439157779600767E+00_FP_REAL,-1.9340989882417283E+00_FP_REAL, 4.1167623735302161E+00_FP_REAL, &
          7.4416188132348919E+00_FP_REAL, &
          1.5000000000000000E+00_FP_REAL,-2.7428321678321677E+00_FP_REAL,-3.0215034965034966E+00_FP_REAL, &
          2.4005244755244757E+00_FP_REAL,-1.9874125874125874E+00_FP_REAL, 4.1234265734265740E+00_FP_REAL, &
          7.4382867132867130E+00_FP_REAL, &
          3.8457374830852502E+00_FP_REAL,-3.1914749661705004E+00_FP_REAL,-2.8484438430311236E+00_FP_REAL, &
          2.3619756427604872E+00_FP_REAL,-1.9742895805142084E+00_FP_REAL, 4.1217861975642771E+00_FP_REAL, &
          7.4391069012178610E+00_FP_REAL],[7,3,3])

       success = same_as_cubspl([zero,two],[one,two],SLOPES2)
       success = same_as_cubspl([zero,one,three],[one,three,-one],SLOPES3) .and. success
       success = same_as_cubspl([zero,one,onep5,three,four,six,6.5_FP_REAL], &
                                [zero,one,-one,two,two,zero,three],SLOPES7) .and. success

       contains

          logical function same_as_cubspl(x,y,slopes) result(ok)
             real(FP_REAL), intent(in) :: x(:),y(:),slopes(:,0:,0:)

             type(fitpack_curve) :: curve
             integer(FP_FLAG)    :: l,r,ierr
             real(FP_REAL)       :: error

             ok = .true.
             do r=END_NOT_A_KNOT,END_SECOND_DERIVATIVE
                do l=END_NOT_A_KNOT,END_SECOND_DERIVATIVE

                   call curve%new_points(x,y)
                   ierr  = curve%interpolate_ends(l,r,LEFT(l),RIGHT(r))
                   error = max(maxval(abs(curve%eval(x)-y)),maxval(abs(curve%dfdx(x,1)-slopes(:,l,r))))

                   if (ierr/=FITPACK_INTERPOLATING_OK .or. .not.error<=200*epsilon(one)) then
                      print *, '[test_end_conditions] m=',size(x),' ends=',l,r,' ierr=',ierr,' error=',error
                      ok = .false.
                   end if
                end do
             end do

          end function same_as_cubspl

    end function test_end_conditions

    ! A cubic polynomial is reproduced under every condition that is consistent with it, and two
    ! not-a-knot ends give the curve of interpolate
    logical function test_end_conditions_polynomial() result(success)

       real(FP_REAL), parameter :: XP(*) = [-one,-0.9_FP_REAL,-half,zero,0.1_FP_REAL,one,1.2_FP_REAL,two]

       type(fitpack_curve) :: curve,same
       real(FP_REAL)       :: xe(31),dl,dr
       integer(FP_FLAG)    :: l,r,ierr,ierr1
       integer(FP_SIZE)    :: m,n

       success = .true.

       ! 4 data and derivatives, or more, determine a cubic
       do m=2,size(XP)
          xe = linspace(XP(1),XP(m),31)
          do r=END_NOT_A_KNOT,END_SECOND_DERIVATIVE
             do l=END_NOT_A_KNOT,END_SECOND_DERIVATIVE
                n = m+count([l,r]/=END_NOT_A_KNOT)
                if (n<4) cycle

                dl = zero; if (l/=END_NOT_A_KNOT) dl = p(XP(1),l)
                dr = zero; if (r/=END_NOT_A_KNOT) dr = p(XP(m),r)

                call curve%new_points(XP(1:m),p(XP(1:m),0))
                ierr = curve%interpolate_ends(l,r,dl,dr)

                if (ierr/=FITPACK_INTERPOLATING_OK .or. curve%knots/=n+4 .or. &
                    .not.all(abs(curve%eval(xe)-p(xe,0))<=1.0e-13_FP_REAL)) then
                   print *, '[test_end_conditions_polynomial] m=',m,' ends=',l,r,' ierr=',ierr, &
                            ' error=',maxval(abs(curve%eval(xe)-p(xe,0)))
                   success = .false.
                end if
             end do
          end do
       end do

       ! Not-a-knot at both ends is the default
       call curve%new_points(XP,sin(3*XP))
       same  = curve
       ierr  = curve%interpolate()
       ierr1 = same%interpolate_ends()
       if (.not.(FITPACK_SUCCESS(ierr) .and. ierr1==ierr .and. same%knots==curve%knots)) then
          print *, '[test_end_conditions_polynomial] interpolate, ierr=',ierr,' knots=',curve%knots,same%knots
          success = .false.
       else
          n = curve%knots
          if (.not.(all(equal(same%t(1:n),curve%t(1:n))) .and. &
                    all(abs(same%c(1:n-4)-curve%c(1:n-4))<=100*epsilon(one)))) then
             print *, '[test_end_conditions_polynomial] not the curve of interpolate'
             success = .false.
          end if
       end if

       contains

          ! The polynomial 2x**3-x**2+3x-1 and its derivatives
          elemental real(FP_REAL) function p(x,order)
             real(FP_REAL), intent(in) :: x
             integer, intent(in) :: order

             select case (order)
                case (0);      p = -one+x*(three-x*(one-two*x))
                case (1);      p = three-x*(two-six*x)
                case default;  p = -two+12*x
             end select
          end function p

    end function test_end_conditions_polynomial

    ! The curve of interpolate_ends is an ordinary spline: every operation of a curve works on it
    logical function test_end_conditions_operations() result(success)

       integer, parameter :: M = 9

       type(fitpack_curve) :: curve,copy
       type(fitpack_periodic_curve) :: periodic
       type(fitpack_convex_curve) :: convex
       real(FP_REAL) :: x(M),y(M),s(M),xe(40),ye(40),slope,area
       real(FP_REAL), allocatable :: roots(:)
       real(FP_COMM), allocatable :: buffer(:)
       integer(FP_FLAG) :: ierr,l,r
       integer :: i

       success = .true.

       ! A sine with its slope at both ends: two more coefficients than data
       x  = pi2*[zero,0.05_FP_REAL,0.2_FP_REAL,0.3_FP_REAL,0.45_FP_REAL,0.6_FP_REAL,0.7_FP_REAL,0.9_FP_REAL,one]
       y  = sin(x+half)
       xe = linspace(zero,pi2,40)
       slope = cos(half)
       call curve%new_points(x,y)
       ierr = curve%interpolate_ends(END_FIRST_DERIVATIVE,END_FIRST_DERIVATIVE,slope,slope)
       ye   = curve%eval(xe)
       call check(ierr==FITPACK_INTERPOLATING_OK .and. all(abs(ye-sin(xe+half))<0.05_FP_REAL),'fit')

       ! Exact integral of the cubic pieces from their end values and slopes
       s    = curve%dfdx(x,1)
       area = sum([(half*(x(i+1)-x(i))*(y(i)+y(i+1))+(x(i+1)-x(i))**2*(s(i)-s(i+1))/12,i=1,M-1)])
       call check(abs(curve%integral(x(1),x(M))-area)<1.0e-14_FP_REAL,'integral')

       roots = curve%zeros(ierr)
       call check(FITPACK_SUCCESS(ierr) .and. size(roots)==2,'number of zeros')
       call check(all(abs(curve%eval(roots))<1.0e-14_FP_REAL),'zeros')

       ! Communication, then knot insertion in the copy
       allocate(buffer(curve%comm_size()))
       call curve%comm_pack(buffer)
       call copy%comm_expand(buffer)
       call copy%insert_knot([one,two,five],ierr)
       call check(FITPACK_SUCCESS(ierr) .and. copy%knots==curve%knots+3,'knot insertion')
       call check(all(abs(copy%eval(xe)-ye)<1.0e-14_FP_REAL),'values after a knot insertion')

       ! More coefficients than data: no least-squares fit on these knots. The curve stays as it is,
       ! and the next fit starts with new knots
       call check(curve%least_squares()==FITPACK_INPUT_ERROR,'least squares on too many knots')
       call check(all(abs(curve%eval(xe)-ye)<=zero),'values after a refused least-squares fit')
       ierr = curve%fit(smoothing=zero)
       call check(ierr==FITPACK_INTERPOLATING_OK .and. curve%knots==M+4,'later fit')

       ! Data on a straight line give this line
       call curve%new_points(x,one-two*x)
       do r=END_NOT_A_KNOT,END_SECOND_DERIVATIVE
          do l=END_NOT_A_KNOT,END_SECOND_DERIVATIVE
             ierr = curve%interpolate_ends(l,r,merge(-two,zero,l==END_FIRST_DERIVATIVE), &
                                               merge(-two,zero,r==END_FIRST_DERIVATIVE))
             call check(FITPACK_SUCCESS(ierr) .and. all(abs(curve%eval(xe)-one+two*xe)<1.0e-13_FP_REAL),'line')
          end do
       end do

       ! Errors leave no spline
       ierr = curve%interpolate_ends(left=3_FP_FLAG)
       call check(ierr==FITPACK_INPUT_ERROR .and. all(ieee_is_nan(curve%eval(x))),'unknown condition')
       slope = curve%eval(one)
       ierr  = curve%interpolate_ends(END_FIRST_DERIVATIVE,left_value=slope)
       call check(ierr==FITPACK_INPUT_ERROR .and. all(ieee_is_nan(curve%eval(x))),'NaN derivative')
       call curve%new_points([one,two,two,three],[one,two,three,four])
       ierr = curve%interpolate_ends()
       call check(ierr==FITPACK_INPUT_ERROR .and. ieee_is_nan(curve%eval(one)),'repeated abscissae')
       call curve%new_points([one],[one])
       call check(curve%interpolate_ends()==FITPACK_INPUT_ERROR,'one point')
       call curve%destroy()
       call check(curve%interpolate_ends()==FITPACK_INPUT_ERROR,'no points')
       call periodic%new_points(x,y)
       ierr = periodic%interpolate_ends()
       call check(ierr==FITPACK_INPUT_ERROR .and. periodic%knots==0,'periodic curve')
       call convex%new_points(x,y)
       ierr = convex%interpolate_ends()
       call check(ierr==FITPACK_INPUT_ERROR .and. convex%knots==0,'convex curve')

       ! The degree is that of the last fit
       ierr = curve%new_fit(x,y,order=5_FP_SIZE)
       call check(FITPACK_SUCCESS(ierr) .and. curve%order==5,'quintic fit')
       ierr = curve%interpolate_ends(left=3_FP_FLAG)
       call check(ierr==FITPACK_INPUT_ERROR .and. curve%order==5,'degree after an unknown condition')

       ! A curve of another type keeps its fit, and continues from it
       ierr = periodic%fit(smoothing=0.1_FP_REAL)
       call check(FITPACK_SUCCESS(ierr) .and. periodic%knots>0,'periodic fit')
       ye   = periodic%eval(xe)
       ierr = periodic%interpolate_ends()
       call check(ierr==FITPACK_INPUT_ERROR .and. all(equal(periodic%eval(xe),ye)),'fit of a periodic curve')
       ierr = periodic%fit(smoothing=0.01_FP_REAL,keep_knots=.true.)
       call check(FITPACK_SUCCESS(ierr) .and. periodic%knots>0,'periodic curve continued')

       y    = exp(half*x)
       call convex%new_points(x,y)
       ierr = convex%set_convexity(spread(-one,1,M))
       ierr = convex%fit(smoothing=0.1_FP_REAL)
       call check(FITPACK_SUCCESS(ierr) .and. convex%knots>0,'convex fit')
       ye   = convex%eval(xe)
       ierr = convex%interpolate_ends()
       call check(ierr==FITPACK_INPUT_ERROR .and. all(equal(convex%eval(xe),ye)),'fit of a convex curve')
       ierr = convex%fit(smoothing=0.01_FP_REAL,keep_knots=.true.)
       call check(FITPACK_SUCCESS(ierr) .and. convex%knots>0,'convex curve continued')

       contains

          subroutine check(ok,what)
             logical, intent(in) :: ok
             character(*), intent(in) :: what
             if (ok) return
             print *, '[test_end_conditions_operations] ',what
             success = .false.
          end subroutine check

    end function test_end_conditions_operations

    ! Taut spline against the routine tautsp of de Boor's PPPACK (https://www.netlib.org/pppack/tautsp.f).
    ! The reference values are those of its result (break, coef) at x(i)+h/3 and x(i)+2*h/3 in each interval
    ! of length h. It was compiled in double precision, and called with gamma = 0, 2.5 and 5.5. The titanium
    ! data are 12 of the 49 points of its routine titand.
    logical function test_taut_spline() result(success)

       real(FP_REAL), parameter :: GAMMAS(3) = [0.0_FP_REAL,2.5_FP_REAL,5.5_FP_REAL]

       real(FP_REAL), parameter :: X_TITAN(12) = [real(FP_REAL) :: 595,635,695,795,855,875,895,915,935,985,1035,1075]
       real(FP_REAL), parameter :: Y_TITAN(12) = [ &
          0.644_FP_REAL,0.652_FP_REAL,0.644_FP_REAL,0.694_FP_REAL,0.907_FP_REAL,1.336_FP_REAL, &
          2.169_FP_REAL,1.598_FP_REAL,0.916_FP_REAL,0.607_FP_REAL,0.603_FP_REAL,0.608_FP_REAL]

       ! A steep step between two lines
       real(FP_REAL), parameter :: X_STEP(10) = [real(FP_REAL) :: 0.0,1.0,2.0,3.5,4.0,5.0,5.5,7.0,8.0,9.0]
       real(FP_REAL), parameter :: Y_STEP(10) = [zero,zero,zero,0.1_FP_REAL,one,two,two,two,two,two]

       ! values(2*(m-1),gamma)
       real(FP_REAL), parameter :: TITAN(22,3) = reshape([ &
          6.4990188761164736E-01_FP_REAL, 6.5225316416142243E-01_FP_REAL, 6.4880667506647249E-01_FP_REAL, &
          6.4507556675529665E-01_FP_REAL, 6.5321805514523190E-01_FP_REAL, 6.7208428177140567E-01_FP_REAL, &
          7.1279146846658203E-01_FP_REAL, 7.7041990863837850E-01_FP_REAL, 9.8342541277601192E-01_FP_REAL, &
          1.1130891640443066E+00_FP_REAL, 1.6627110195070041E+00_FP_REAL, 1.9859527321043897E+00_FP_REAL, &
          2.1154342128996686E+00_FP_REAL, 1.8900628705011038E+00_FP_REAL, 1.3274410177832141E+00_FP_REAL, &
          1.0989068970023006E+00_FP_REAL, 6.5402275405186383E-01_FP_REAL, 5.8819967087942615E-01_FP_REAL, &
          6.1915839995708533E-01_FP_REAL, 6.1447116539893742E-01_FP_REAL, 5.9570010234470772E-01_FP_REAL, &
          5.9564957158426934E-01_FP_REAL, &
          6.4934093208971222E-01_FP_REAL, 6.5177850948901572E-01_FP_REAL, 6.4968047116794836E-01_FP_REAL, &
          6.4624062822393114E-01_FP_REAL, 6.4716857144030349E-01_FP_REAL, 6.5867891766329678E-01_FP_REAL, &
          7.4229493910473243E-01_FP_REAL, 8.0871254791260028E-01_FP_REAL, 9.6761845391396772E-01_FP_REAL, &
          1.0930122359410985E+00_FP_REAL, 1.7075591509887873E+00_FP_REAL, 2.0513020977235850E+00_FP_REAL, &
          2.0097186872084083E+00_FP_REAL, 1.8156589350462737E+00_FP_REAL, 1.3546207984918985E+00_FP_REAL, &
          1.1148785382902875E+00_FP_REAL, 6.8892498617385134E-01_FP_REAL, 6.2948718954196259E-01_FP_REAL, &
          6.0484382428862926E-01_FP_REAL, 6.0347735995396568E-01_FP_REAL, 6.0354105049756990E-01_FP_REAL, &
          6.0513589918159782E-01_FP_REAL, &
          6.4942472798259299E-01_FP_REAL, 6.5184941370606875E-01_FP_REAL, 6.4954994295019175E-01_FP_REAL, &
          6.4606659060025562E-01_FP_REAL, 6.4809309125077530E-01_FP_REAL, 6.6084179904388973E-01_FP_REAL, &
          7.3647618130941206E-01_FP_REAL, 7.9559235619079205E-01_FP_REAL, 9.8553546617379428E-01_FP_REAL, &
          1.1181820129897753E+00_FP_REAL, 1.6538289305115133E+00_FP_REAL, 2.0082349671434376E+00_FP_REAL, &
          2.0064798675387538E+00_FP_REAL, 1.8090551929286283E+00_FP_REAL, 1.3708166363921468E+00_FP_REAL, &
          1.1335992433522579E+00_FP_REAL, 6.7432663724182929E-01_FP_REAL, 6.2420504274106914E-01_FP_REAL, &
          6.0491191510186759E-01_FP_REAL, 6.0350912144942870E-01_FP_REAL, 6.0352539755762580E-01_FP_REAL, &
          6.0511860372118098E-01_FP_REAL],[22,3])
       real(FP_REAL), parameter :: STEP(18,3) = reshape([real(FP_REAL) :: &
          -5.2919465786064435E-02_FP_REAL, -4.2335572628851549E-02_FP_REAL, 4.2335572628851542E-02_FP_REAL, &
          5.2919465786064442E-02_FP_REAL, -1.9474429299403795E-01_FP_REAL, -2.7201132535093764E-01_FP_REAL, &
          3.7181801533108316E-01_FP_REAL, 6.8646917068548052E-01_FP_REAL, 1.5072844447932741E+00_FP_REAL, &
          1.8390317638885258E+00_FP_REAL, 2.0204603394698362E+00_FP_REAL, 2.0151991093204500E+00_FP_REAL, &
          1.9777859171470349E+00_FP_REAL, 1.9853854718072597E+00_FP_REAL, 2.0038972075180639E+00_FP_REAL, &
          2.0031177660144515E+00_FP_REAL, 1.9968822339855488E+00_FP_REAL, 1.9961027924819359E+00_FP_REAL, &
          0.0, 0.0, 0.0, &
          0.0, 1.0304880956491867E-02_FP_REAL, 3.7043833728802170E-02_FP_REAL, &
          3.0366610265087390E-01_FP_REAL, 6.3595197808395798E-01_FP_REAL, 1.5682754545698705E+00_FP_REAL, &
          1.8952488383960466E+00_FP_REAL, 2.0, 2.0, &
          2.0, 2.0, 2.0, &
          2.0, 2.0, 2.0, &
          0.0, 0.0, 0.0, &
          0.0, 1.0210581241157963E-02_FP_REAL, 3.6734207925513310E-02_FP_REAL, &
          3.0687300784130822E-01_FP_REAL, 6.4083637097227608E-01_FP_REAL, 1.5626673016439958E+00_FP_REAL, &
          1.8924447619331093E+00_FP_REAL, 2.0, 2.0, &
          2.0, 2.0, 2.0, &
          2.0, 2.0, 2.0],[18,3])

       type(fitpack_curve) :: curve
       real(FP_REAL)       :: xe(500),ye(500),overshoot(3)
       integer             :: i

       success = .true.

       do i=1,size(GAMMAS)
          call same_as_tautsp('titanium',X_TITAN,Y_TITAN,GAMMAS(i),TITAN(:,i))
          call same_as_tautsp('step',X_STEP,Y_STEP,GAMMAS(i),STEP(:,i))

          ! The step increases from 0 to 2
          xe = linspace(X_STEP(1),X_STEP(10),size(xe))
          ye = curve%eval(xe)
          overshoot(i) = max(maxval(ye)-two,-minval(ye))
       end do

       if (.not.(overshoot(1)>0.1_FP_REAL .and. all(overshoot(2:3)<=10*epsilon(one)))) then
          print *, '[test_taut_spline] overshoot: ',overshoot
          success = .false.
       end if

       contains

          subroutine same_as_tautsp(name,x,y,gamma,values)
             character(*), intent(in) :: name
             real(FP_REAL), intent(in) :: x(:),y(:),gamma,values(:)

             integer(FP_FLAG) :: ierr
             integer          :: j
             real(FP_REAL)    :: xp(2,size(x)-1),error

             do j=1,size(x)-1
                xp(:,j) = x(j)+[one,two]*(x(j+1)-x(j))/three
             end do

             call curve%new_points(x,y)
             ierr  = curve%interpolate_taut(gamma)
             error = max(maxval(abs(curve%eval(reshape(xp,[size(xp)]))-values)),maxval(abs(curve%eval(x)-y)))

             if (ierr/=FITPACK_INTERPOLATING_OK .or. .not.error<=100*epsilon(one)) then
                print *, '[test_taut_spline] ',name,' gamma=',gamma,' ierr=',ierr,' error=',error
                success = .false.
             end if

          end subroutine same_as_tautsp

    end function test_taut_spline

    ! With gamma=0, a cubic polynomial is reproduced, and the curve is that of interpolate
    logical function test_taut_polynomial() result(success)

       real(FP_REAL), parameter :: XP(*) = [-one,-0.9_FP_REAL,-half,zero,0.1_FP_REAL,one,1.2_FP_REAL,two]

       type(fitpack_curve) :: curve,same
       real(FP_REAL)       :: xe(31),ye(31)
       integer(FP_FLAG)    :: ierr,ierr1
       integer(FP_SIZE)    :: m,n

       success = .true.

       do m=4,size(XP)

          xe = linspace(XP(1),XP(m),31)
          ye = -one+xe*(three-xe*(one-two*xe))
          call curve%new_points(XP(1:m),-one+XP(1:m)*(three-XP(1:m)*(one-two*XP(1:m))))
          ierr = curve%interpolate_taut(zero)

          if (ierr/=FITPACK_INTERPOLATING_OK .or. curve%knots/=m+4 .or. &
              .not.all(abs(curve%eval(xe)-ye)<=1.0e-14_FP_REAL)) then
             print *, '[test_taut_polynomial] m=',m,' ierr=',ierr,' error=',maxval(abs(curve%eval(xe)-ye))
             success = .false.
          end if

       end do

       call curve%new_points(XP,sin(3*XP))
       same  = curve
       ierr  = curve%interpolate()
       ierr1 = same%interpolate_taut(zero)
       n     = curve%knots
       if (.not.(FITPACK_SUCCESS(ierr) .and. ierr1==ierr .and. same%knots==n)) then
          print *, '[test_taut_polynomial] interpolate, ierr=',ierr,ierr1,' knots=',n,same%knots
          success = .false.
       else if (.not.(all(equal(same%t(1:n),curve%t(1:n))) .and. &
                      all(abs(same%c(1:n-4)-curve%c(1:n-4))<=100*epsilon(one)))) then
          print *, '[test_taut_polynomial] not the curve of interpolate'
          success = .false.
       end if

    end function test_taut_polynomial

    ! A taut curve is an ordinary spline with multiple knots: the operations of a curve work on it
    logical function test_taut_operations() result(success)

       integer, parameter :: M = 6

       type(fitpack_curve) :: curve,copy
       type(fitpack_periodic_curve) :: periodic
       type(fitpack_convex_curve) :: convex
       real(FP_REAL) :: x(M),y(M),xe(41),ye(41),bend(3),a(1),b(1)
       real(FP_REAL), allocatable :: roots(:),xm(:),ym(:)
       real(FP_COMM), allocatable :: buffer(:)
       integer(FP_FLAG) :: ierr
       integer(FP_SIZE) :: n
       integer :: i

       success = .true.

       ! Two lines, y = 1-x and y = x/2-2: the slope jumps at a triple knot at x=2
       x  = [zero,one,two,three,four,five]
       y  = [one,zero,-one,-half,zero,half]
       xe = linspace(zero,five,41)
       ye = max(one-xe,half*xe-two)
       call curve%new_points(x,y)
       ierr = curve%interpolate_taut()
       n    = curve%knots
       call check(ierr==FITPACK_INTERPOLATING_OK .and. n==12 .and. count(equal(curve%t(1:n),two))==3,'fit')
       call check(all(abs(curve%eval(xe)-ye)<1.0e-14_FP_REAL),'values')

       bend = curve%dfdx([1.5_FP_REAL,two,2.5_FP_REAL],1)
       call check(all(abs(bend-[-one,half,half])<1.0e-14_FP_REAL),'slopes')
       bend = curve%dfdx([1.5_FP_REAL,two,2.5_FP_REAL],2)
       call check(all(abs(bend)<1.0e-13_FP_REAL),'second derivatives')
       call check(abs(curve%integral(zero,five)+0.75_FP_REAL)<1.0e-14_FP_REAL,'integral')
       call check(abs(curve%integral(1.5_FP_REAL,2.5_FP_REAL)+0.8125_FP_REAL)<1.0e-14_FP_REAL,'integral over the bend')

       ! Its zeros, and one zero at the bend itself
       roots = curve%zeros(ierr)
       call check(FITPACK_SUCCESS(ierr) .and. size(roots)==2,'number of zeros')
       if (size(roots)==2) call check(all(abs(roots-[one,four])<1.0e-14_FP_REAL),'zeros')
       call copy%new_points(x,y+one)
       ierr  = copy%interpolate_taut()
       roots = copy%zeros(ierr)
       call check(FITPACK_SUCCESS(ierr) .and. size(roots)==1,'one zero at the bend')
       if (size(roots)==1) call check(abs(roots(1)-two)<1.0e-14_FP_REAL,'zero at the bend')

       ! The Fourier coefficients are not available with a multiple knot
       call curve%fourier_coefficients([one],a,b,ierr)
       call check(ierr==FITPACK_INPUT_ERROR .and. ieee_is_nan(a(1)) .and. ieee_is_nan(b(1)),'Fourier coefficients')

       ! Communication, then knot insertion in the copy
       allocate(buffer(curve%comm_size()))
       call curve%comm_pack(buffer)
       call copy%comm_expand(buffer)
       call check(copy%knots==n .and. all(abs(copy%eval(xe)-curve%eval(xe))<=zero),'communication')
       call copy%insert_knot([half,two,2.25_FP_REAL,four],ierr)
       call check(FITPACK_SUCCESS(ierr) .and. copy%knots==n+4,'knot insertion')
       call check(all(abs(copy%eval(xe)-ye)<1.0e-14_FP_REAL),'values after a knot insertion')
       call check(size(copy%zeros())==2,'zeros after a knot insertion')

       ! More coefficients than data: no least-squares fit on these knots
       call check(curve%least_squares()==FITPACK_INPUT_ERROR,'least squares on too many knots')
       call check(all(abs(curve%eval(xe)-ye)<1.0e-14_FP_REAL),'values after a refused least-squares fit')
       ierr = curve%fit(smoothing=zero)
       call check(ierr==FITPACK_INTERPOLATING_OK .and. curve%knots==M+4,'later fit')

       ! The largest number of knots: the slopes of the data change by 1,3,1,3...
       allocate(xm(150),ym(150))
       xm = [(i,i=0,149)]
       ym(1) = zero
       ym(2) = -150*one
       do i=3,size(ym)
          ym(i) = 2*ym(i-1)-ym(i-2)+merge(three,one,mod(i,2)==0)
       end do
       call curve%new_points(xm,ym)
       ierr = curve%interpolate_taut()
       call check(ierr==FITPACK_INTERPOLATING_OK .and. curve%knots==2*size(xm)+1,'largest number of knots')
       call check(all(abs(curve%eval(xm)-ym)<1.0e-11_FP_REAL),'data with the largest number of knots')
       call check(all(curve%dfdx(linspace(xm(1),xm(150),700),2)>=zero),'convex data give a convex curve')
       ierr = curve%fit(smoothing=zero)
       call check(ierr==FITPACK_INTERPOLATING_OK .and. all(abs(curve%eval(xm)-ym)<1.0e-9_FP_REAL),'fit after it')

       ! Errors leave no spline
       call curve%new_points(x,y)
       ierr = curve%interpolate_taut(-0.1_FP_REAL)
       call check(ierr==FITPACK_INPUT_ERROR .and. all(ieee_is_nan(curve%eval(x))),'negative gamma')
       ierr = curve%interpolate_taut(6.1_FP_REAL)
       call check(ierr==FITPACK_INPUT_ERROR .and. all(ieee_is_nan(curve%eval(x))),'gamma larger than 6')
       a    = curve%eval(one)
       ierr = curve%interpolate_taut(a(1))
       call check(ierr==FITPACK_INPUT_ERROR .and. all(ieee_is_nan(curve%eval(x))),'NaN gamma')
       call curve%insert_knot(half,ierr)
       call check(ierr==FITPACK_INPUT_ERROR .and. curve%knots==0,'knot insertion without a spline')
       y(3) = a(1)
       call curve%new_points(x,y)
       ierr = curve%interpolate_taut()
       call check(ierr==FITPACK_INPUT_ERROR .and. all(ieee_is_nan(curve%eval(x))),'NaN data')
       y(3) = -one
       call curve%new_points(x(1:3),y(1:3))
       call check(curve%interpolate_taut()==FITPACK_INPUT_ERROR,'three points')
       x(4) = x(3)
       call curve%new_points(x,y)
       call check(curve%interpolate_taut()==FITPACK_INPUT_ERROR,'repeated abscissae')
       call curve%destroy()
       call check(curve%interpolate_taut()==FITPACK_INPUT_ERROR,'no points')

       ! The degree is that of the last fit
       x(4) = three
       ierr = curve%new_fit(x,y,order=5_FP_SIZE)
       call check(FITPACK_SUCCESS(ierr) .and. curve%order==5,'quintic fit')
       ierr = curve%interpolate_taut(-one)
       call check(ierr==FITPACK_INPUT_ERROR .and. curve%order==5,'degree after a negative gamma')

       ! A curve of another type keeps its fit
       call convex%new_points(x,y)
       ierr = convex%interpolate_taut()
       call check(ierr==FITPACK_INPUT_ERROR .and. convex%knots==0,'convex curve')
       ierr = periodic%new_fit(x,y,smoothing=one)
       call check(FITPACK_SUCCESS(ierr) .and. periodic%knots>0,'periodic fit')
       ye   = periodic%eval(xe)
       ierr = periodic%interpolate_taut()
       call check(ierr==FITPACK_INPUT_ERROR .and. all(equal(periodic%eval(xe),ye)),'periodic curve')

       contains

          subroutine check(ok,what)
             logical, intent(in) :: ok
             character(*), intent(in) :: what
             if (ok) return
             print *, '[test_taut_operations] ',what
             success = .false.
          end subroutine check

    end function test_taut_operations

    ! ODE-style reciprocal error weight
    elemental real(FP_REAL) function rewt(RTOL,ATOL,x)
       real(FP_REAL), intent(in) :: RTOL,ATOL,x
       rewt = one/(RTOL*abs(x)+ATOL)
    end function rewt

    ! Simple linspace function
    pure function linspace(x1,x2,n)
       real(FP_REAL), intent(in) :: x1,x2
       integer,       intent(in) :: n
       real(FP_REAL), dimension(max(2,n)) :: linspace

       integer :: nx,i
      real(FP_REAL) :: dx

       nx = max(n,2)
       dx = (x2-x1)/(nx-1)
       forall(i=1:nx) linspace(i) = x1+dx*(i-1)

    end function linspace

    ! Compare two communication buffers bit for bit. One slot at a time: a transfer of a whole
    ! buffer needs a temporary that overflows the stack of the Intel compilers
    pure logical function same_bits(buf1,buf2)
       real(FP_COMM), intent(in) :: buf1(:),buf2(:)
       integer(FP_SIZE) :: i

       same_bits = size(buf1)==size(buf2)
       do i = 1, merge(size(buf1),0,same_bits)
          same_bits = same_bits .and. all(transfer(buf1(i),[0_FP_SIZE])==transfer(buf2(i),[0_FP_SIZE]))
       end do

    end function same_bits

    ! Flatten 1D grid vectors into scattered (x,y) coordinate arrays
    pure subroutine meshgrid(xg, yg, xs, ys)
       real(FP_REAL), intent(in)  :: xg(:), yg(:)
       real(FP_REAL), intent(out) :: xs(size(xg)*size(yg)), ys(size(xg)*size(yg))
       integer :: i, j, nx
       nx = size(xg)
       forall(j=1:size(yg), i=1:nx)
          xs((j-1)*nx+i) = xg(i)
          ys((j-1)*nx+i) = yg(j)
       end forall
    end subroutine meshgrid


end module fitpack_curve_tests
