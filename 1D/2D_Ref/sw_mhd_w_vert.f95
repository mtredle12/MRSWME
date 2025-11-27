module common_data
   implicit none
   integer, parameter :: dp = selected_real_kind(p=15)
   integer :: n, m, BCcase, wr_flag, sponge_on, tind, nm_same, nmo
   real(kind=dp) :: CFL, dy, dz, g, Omega, fbeta, zmax, fmax
   real(kind=dp) :: pi=4.0_dp*datan(1.0_dp), Tf, theta, y0, yN
   real(kind=dp), allocatable, dimension(:) :: f, z, zn, zs, TfVec
   real(kind=dp), allocatable, dimension(:,:) :: ap, am, bp, bm, ww, cc
   real(kind=dp), allocatable, dimension(:,:) :: wwn, wws, ccn, ccs 
   real(kind=dp), allocatable, dimension(:,:) :: wwu, wwd, ccu, ccd 
   real(kind=dp), allocatable, dimension(:,:,:) :: U0, U, Un, Us, Uu, Ud
   real(kind=dp), allocatable, dimension(:,:,:) :: Dm0, Dm, Dmn, Dms, Dmu
   real(kind=dp), allocatable, dimension(:,:,:) :: Dmd, Gy, DmGy, Hz, DmHz
   !real(kind=dp), allocatable, dimension(:,:,:) :: Uold, Dm_old
   character(len=50) :: fdr, st
   character(len=50), dimension(10) :: fd
end module common_data

!include "ICs/low_r_wb_ic.f95"
include "ICs/mid_r_wb_ic.f95"
!include "ICs/smooth_bump_ic.f95" 
!include "ICs/smooth_bump_wzf_wb_ic.f95" 
!include "ICs/smooth_bump_ic_wB.f95"  

include "BCs/bc_cases.f95"

include "reconstruction.f95"
include "num_methods.f95"
include "mhd_moment_calcs.f95"

program sw_mhd_ref
   use common_data

! 
! Variable Type -------------------------------------------------------
!
   integer :: i, j
   real(kind=dp) :: dt, t, start, finish, sl, sr, sm, sigy
   real(kind=dp), allocatable, dimension(:) :: y, zeta
   character(len=50) :: fidy, fidz, fidt, fidtmp, file_name
   character(len=50) :: file_description, subfdr

! 
! Data Input ----------------------------------------------------------
!
   allocate(TfVec(10))
   call config()
   tind = 1
   Tf = TfVec(1)
   print*, "Times where Data is Saved:"
   do i = 1,10
      if (TfVec(i) > 0._dp) print*, TfVec(i)
   enddo

   if (nm_same == 1) then
      print *, "The number of cells is the same in y and zeta."
      print *, "Enter the number of spatial cells: "
      read *, n
      m = n
   else
      print *, "The number of cells is different in y and zeta."
      print *, "Enter the number of y spatial cells: "
      read *, n
      print *, "Enter the number of zeta spatial cells: "
      read *, m
   endif

   call cpu_time(start)

! 
! Initialization ------------------------------------------------------
!
   allocate( z(0:n+1) )
   allocate( f(0:n+1) )
   allocate( y(0:n+1) )
   allocate( zeta(0:m+1) )

   allocate( zn(0:n+1), zs(0:n+1) )

   allocate( ap(0:n+1,0:m+1), am(0:n+1,0:m+1) )
   allocate( bp(0:n+1,0:m+1), bm(0:n+1,0:m+1) ) 

   allocate( ww(0:n+1,0:m+1), cc(0:n+1,0:m+1) )
   allocate( wwn(0:n+1,0:m+1), wws(0:n+1,0:m+1) )
   allocate( wwu(0:n+1,0:m+1), wwd(0:n+1,0:m+1) )
   allocate( ccn(0:n+1,0:m+1), ccs(0:n+1,0:m+1) )
   allocate( ccu(0:n+1,0:m+1), ccd(0:n+1,0:m+1) ) 

   wwu(:,:) = 0._dp
   wwd(:,:) = 0._dp

   allocate( U0(5,0:n+1,0:m+1) )
   allocate( U(5,0:n+1,0:m+1) )
   allocate( Un(5,0:n+1,0:m+1), Us(5,0:n+1,0:m+1) )
   allocate( Uu(5,0:n+1,0:m+1), Ud(5,0:n+1,0:m+1) )

   allocate( Dm0(1,0:n+1,0:m+1) )
   allocate( Dm(1,0:n+1,0:m+1) )
   allocate( Dmn(1,0:n+1,0:m+1), Dms(1,0:n+1,0:m+1) )
   allocate( Dmu(1,0:n+1,0:m+1), Dmd(1,0:n+1,0:m+1) )

   allocate( Gy(5,0:n+1,0:m+1), Hz(5,0:n+1,0:m+1) )
   allocate( DmGy(1,0:n+1,0:m+1), DmHz(1,0:n+1,0:m+1) )

   ! Computational domain..................................
   Omega = yN-y0
   dy = Omega/n
   dz = 1._dp/m

   do i = 0,n+1
      y(i) = y0+i*dy-dy/2.0_dp
   enddo
   do j = 0,m+1
      zeta(j) = j*dz-dz/2.0_dp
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
   enddo

   ! zero extrapolation BCs on z
   z(0) = z(1)
   z(n+1) = z(n)

   zmax = maxval(dabs(z))
   fmax = maxval(dabs(f))

   ! Initialize Variables of interest......................
   U(:,:,:) = 0.0_dp
   Dm(:,:,:) = 0.0_dp

   call IC_U(y,zeta)
   call IC_Dm(y,zeta)
   ccu(:,:) = 0._dp
   ccd(:,:) = 0._dp
   wwu(:,:) = 0._dp
   wwd(:,:) = 0._dp

   do i = 0,n+1
      do j = 0,m+1
         U0(:,i,j) = U(:,i,j)
         Dm0(:,i,j) = Dm(:,i,j)
      enddo
   enddo

!
! Time Evolution ------------------------------------------------------
!
   t = 0._dp
   ! Initialize files for writing..........................
   write(fidy, '(i0)') n
   write(fidz, '(i0)') m
   write(fidtmp, '(i0)') nmo

   file_description =trim(adjustl(fidy))//'_'&
                     //trim(adjustl(fidz))//'_nmo'&
                     //trim(adjustl(fidtmp))//'.txt'

   file_name = trim(fdr)//"/sol_t_"//file_description
   open(10, file = file_name)
   write(10,*) t

   ! Writing ICs...........................................
   file_name = trim(fdr)//"/U0_"//file_description
   open(20,file=file_name)
   do j = 1,m
      do i = 1,n
         write(20,*) y(i), zeta(j), U(:,i,j)
      enddo
   enddo

   file_name = trim(fdr)//"/Dm0_"//file_description
   open(30,file=file_name)
   do j = 1,m
      do i = 1,n
         write(30,*) y(i), zeta(j), Dm(:,i,j)
      enddo
   enddo

   ! Writing Bottom Topography.............................
   file_name = trim(fdr)//"/Z_"//file_description
   open(20,file=file_name)
   do i = 1,n
      write(20,*) y(i), z(i)
   enddo

   ! Time Evolution Loop...................................
   dt = 0._dp
   print*, "t = ", t
   do while (t < maxval(TfVec))
      ! Evolve in time
      call evolve(t,dt)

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
         open(40,file=file_name)
         do j = 1,m
            do i = 1,n
               write(40,*) y(i), zeta(j), U(:,i,j)
            enddo
         enddo

         file_name = trim(subfdr)//"/Dm_"//file_description
         open(50,file=file_name)
         do j = 1,m
            do i = 1,n
               write(50,*) y(i), zeta(j), Dm(:,i,j)
            enddo
         enddo

      endif
   enddo

   close(10)
   close(20)
   close(30)
   close(40)
   close(50)

   ! Compute runtime.......................................
   call cpu_time(finish)
   print*, "Run time = ", finish-start
   print*, "n:", n, "   m:", m, "   nmo:", nmo

end program sw_mhd_ref



