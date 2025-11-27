 ! Mid Rossby Number WITH Magnetic Field ICs

 !==============================================================================

 subroutine config()
    use common_data
   integer :: i
   print*, "Mid Rossby Number with B Example:"

   ! nm_same = 1 if you want n=m, 0 otherwise
   nm_same = 0

   ! Code Constants........................................
   g = 1.0_dp        ! gravitational constant
   theta = 1.0_dp    ! Used in generalized minmod limiter
   CFL = 0.45_dp

   nmo = 0
   print*, "Number of Moments:", nmo

   ! Domain................................................
   y0 = -20.0_dp
   yN = 20.0_dp

   ! BC type...............................................
   BCcase = 1 ! zero-extrapolation
   !BCcase = 2 ! periodic

   ! Output folder.........................................
   fdr = "Results/Mid_R_wB"

   sponge_on = 0

   ! Final Times Recorded..................................
   TfVec(1) = 5._dp
   TfVec(2) = 10._dp
   !TfVec(3) = 20._dp
   !TfVec(4) = 30._dp
   !TfVec(5) = 40._dp

   ! Folder vector
   fd(1) = "t5"
   fd(2) = "t10"
   !fd(3) = "t20"
   !fd(4) = "t30"
   !fd(5) = "t40"

end subroutine config

! =============================================================================

subroutine IC_U(y,zeta)
   use common_data
   integer :: i
   real(kind=dp) :: L,Umax
   real(kind=dp), dimension(0:n+1) :: y
   real(kind=dp), dimension(0:m+1) :: zeta

   L = 1._dp
   Umax = 1.1_dp

   do j = 1,m
      do i = 1,n
         ! Main variables...................................
         U(1,i,j) = 1.0_dp
         U(2,i,j) = U(1,i,j)*Umax*( &
                  1.0_dp+dtanh(4.0_dp*y(i)/L+2.0_dp))&
                  *(1.0_dp-dtanh(4.0_dp*y(i)/L-2.0_dp))&
                  /((1.0_dp+dtanh(2.0_dp))**2)
         U(3,i,j) = 0.0_dp
         U(4,i,j) = 0.0_dp
         U(5,i,j) = 1.1_dp

         ! Sinusoidal profile.............................
         U(3,i,j) = 0.25_dp*dsin(2._dp*pi*zeta(j))

         ! Vertical coupling...............................
         ww(:,:) = 0._dp
         CC(:,:) = 0._dp
      enddo
   enddo

   call ghost(5,U)

end subroutine IC_U

!======================================================================

subroutine IC_Dm(y,zeta)
   use common_data
   ! Initial Conditions for magnetic field derivatives 
   integer :: i, j
   real(kind=dp), dimension(0:n+1) :: y
   real(kind=dp), dimension(0:m+1) :: zeta

   do i = 1,n
      do j = 1,m
         Dm(1,i,j) = 0.0_dp !B = (hb)_y
      enddo
   enddo
   call ghost(1,Dm)

end subroutine IC_Dm

!==============================================================================

subroutine Bottom(x,B)
   ! Must enter scalars in for both x and B
   use common_data
   integer :: i
   real(kind=dp) :: B, x

   B = 0.0_dp
   
end subroutine Bottom

!==============================================================================

subroutine Coriolis(x,f)
   ! Must enter scalars for both x and f
   integer,parameter :: dp=selected_real_kind(p=15)
   real(kind=dp) :: f, x

   f =1.0_dp
   
end subroutine Coriolis

!==============================================================================






