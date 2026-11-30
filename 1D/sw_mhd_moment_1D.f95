module common_data
   implicit none
   integer, parameter :: dp = selected_real_kind(p=15)
   integer :: n, BCcase, nmo, tind, ntot, maxc_cellcount, c_cellcount, t_imcount
   real(kind=dp) :: CFL, dy, g, Omega, fbeta, zmax, fmax, maxrelcplx
   real(kind=dp) :: pi=4.0_dp*datan(1.0_dp), Tf, theta, y0, yN
   real(kind=dp), allocatable, dimension(:) :: f, z, zn, zs, TfVec
   real(kind=dp), allocatable, dimension(:) :: ap, am, PHIof1
   real(kind=dp), allocatable, dimension(:,:) :: Dm0, Dm, Dmn, Dms
   real(kind=dp), allocatable, dimension(:,:) :: U0, U, Un, Us, GAM
   real(kind=dp), allocatable, dimension(:,:) :: Uold, Uold2, Dm_old
   real(kind=dp), allocatable, dimension(:,:) :: Dm_old2, Gy, DmGy
   real(kind=dp), allocatable, dimension(:,:,:) :: AA, BB
   character(len=50) :: fdr, st
   character(len=50), dimension(10) :: fd
end module common_data

!include "ICs/low_r_wb_ic.f95"
!include "ICs/mid_r_wb_ic.f95"
!include "ICs/smooth_bump_ic.f95"
!include "ICs/smooth_bump_ic_wB.f95"
!include "ICs/RP_nob_ic.f95"
!include "ICs/RP_wb_ic.f95" 
!include "ICs/smooth_bump_wzf_ic.f95"
!include "ICs/smooth_bump_wzf_wb_ic.f95"

include "ICs/error_test_linear_ic.f95"
!include "ICs/error_test_quadratic_ic.f95"

include "BCs/bc_cases.f95"

include "reconstruction.f95"
include "num_methods.f95"
include "mhd_moment_calcs.f95"
!include "old_mhd_moment_calcs.f95" *Slight errors in this one

program sw_mhd_moment_run
   use common_data

! 
! Variable Type -------------------------------------------------------
!
   integer :: i, tcount
   real(kind=dp) :: dt, t, start, finish, sl, sr, sm, sigy
   real(kind=dp), allocatable, dimension(:) :: y
   character(len=50) :: fid, fidt, fidtmp, file_name
   character(len=50) :: file_description, subfdr

! 
! Data Input ----------------------------------------------------------
!
   allocate(TfVec(10))
   call config()
   !print*, "TfVec", TfVec
   tind = 1
   Tf = TfVec(1)
   print*, "Times where Data is Saved:"
   do i = 1,10
      if (TfVec(i) > 0._dp) print*, TfVec(i)
   enddo

   print *, "Enter the number of spatial cells:"
   read *, n

   call cpu_time(start)

! 
! Initialization ------------------------------------------------------
!
   ntot = 5+4*nmo
   allocate( z(0:n+1) )
   allocate( f(0:n+1) )
   allocate( y(0:n+1) ) 

   allocate( zn(0:n+1), zs(0:n+1) )
   allocate( ap(0:n+1), am(0:n+1) )

   allocate( U(ntot,0:n+1)     , U0(ntot,0:n+1) )
   allocate( Un(ntot,0:n+1)    , Us(ntot,0:n+1) )
   allocate( Uold(ntot,0:n+1)  , Uold2(ntot,0:n+1) )

   allocate( Dm(1,0:n+1)       , Dm0(1,0:n+1) )
   allocate( Dmn(1,0:n+1)      , Dms(1,0:n+1) )
   allocate( Dm_old(1,0:n+1)   , Dm_old2(1,0:n+1) ) 

   allocate( Gy(ntot,0:n+1) )
   allocate( DmGy(1,0:n+1) )

   allocate( AA(3,3,3) )
   allocate( BB(3,3,3) )
   allocate( GAM(3,3) )
   allocate( PHIof1(3) )
   call coefs()

   ! Computational Domain..................................
   Omega = yN-y0
   dy = Omega/n

   do i = 0,n+1
      y(i) = y0+i*dy-dy/2.0_dp ! Setting grid
   enddo

   ! Source terms..........................................
   do i = 0,n+1
      call Bottom(y(i), z(i))    ! Bottom Topography
      call Coriolis(y(i), f(i))  ! Coriolis parameter
   enddo
   ! reconstruct z using minmod limiter
   do i = 1,n
      sl = z(i)-z(i-1)
      sr = z(i+1)-z(i)
      sm = 0.5_dp*( sl+sr )
      call minmod(theta*sl, sm, theta*sr, sigy )

      zn(i) = z(i) + 0.5_dp*sigy
      zs(i) = z(i) - 0.5_dp*sigy
      !print*, "zs, z, zn = ", zs(i), z(i), zn(i), i
   enddo

   call ghost_ns_scalar(zn, zs)

   zmax = maxval(dabs(z))
   fmax = maxval(dabs(f))

   ! Initialize Variables of interest......................
   U(:,:) = 0.0_dp
   Dm(:,:) = 0.0_dp

   maxrelcplx = 0._dp
   t_imcount = 0

   call IC_U(y)
   call IC_Dm()

   do i = 0,n+1
      U0(:,i) = U(:,i)
      Dm0(:,i) = Dm(:,i)
   enddo

!
! Time Evolution ------------------------------------------------------
!
   t = 0._dp
   ! Initialize files for writing..........................
   write(fid, '(i0)') n
   write(fidtmp, '(i0)') nmo
   file_description = trim(adjustl(fid))//'_nmo'&
                      //trim(adjustl(fidtmp))//'.txt'

   file_name = trim(fdr)//"/sol_t_"//file_description
   open(10, file = file_name)
   write(10,*) t

   ! Writing ICs...........................................
   
   file_name = trim(fdr)//"/U0_"//file_description
   open(20,file=file_name)
   do i = 1,n
      write(20,*) y(i), U(:,i)
   enddo

   file_name = trim(fdr)//"/Dm0_"//file_description
   open(20,file=file_name)
   do i = 1,n
      write(20,*) y(i), Dm(:,i)
   enddo

   ! Writing Bottom Topography.............................
   file_name = trim(fdr)//"/Z_"//file_description
   open(20,file=file_name)
   do i = 1,n
      write(20,*) y(i), z(i)
   enddo


   ! Time evolution loop...................................
   tcount = 0
   dt = 0._dp
   print*, "t = ", t
   do while (t < maxval(TfVec))
      tcount = tcount+1
      ! Evolve in time
      call evolve(t,dt)

      ! If evolve subroutine is not finished
      !dt = 0.1_dp

      t = t+dt
      print*, "t = ", t, "     dt = ", dt
      write(10,*) t

      ! Writing file at TfVec value
      if ( dabs(t-TfVec(tind)) < 1.e-10 ) then
         subfdr = trim(fdr)//"/"//trim(fd(tind))
         print*, "save folder:", subfdr

         if (dabs(TfVec(tind) - maxval(TfVec)) > 1.d-10 ) then
            tind = tind+1
            Tf = TfVec(tind)
         endif

         file_name = trim(subfdr)//"/U_"//file_description
         open(30,file=file_name)
         do i = 1,n
            write(30,*) y(i), U(:,i)
         enddo

         file_name = trim(subfdr)//"/Dm_"//file_description
         open(40,file=file_name)
         do i = 1,n
            write(40,*) y(i), Dm(:,i)
         enddo

      endif
   enddo

   close(10)
   close(20)
   close(30)
   close(40)

   ! Compute runtime.......................................
   call cpu_time(finish)
   print*, "Run time = ", finish-start
   print*, "n:", n, "   nmo:", nmo
   print*, "Max number of cells having complex e-values:  ", maxc_cellcount
   print*, "Max relative complex part in full simulation: ", maxrelcplx
   print*, "Number of time steps complex e-values exist:  ", t_imcount
   print*, "Total number of time steps:                   ", tcount

end program sw_mhd_moment_run



