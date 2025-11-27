! Middle-large (> ~1) Rossby Number WITH Magnetic Field ICs

!==============================================================================

subroutine config()
   use common_data
   integer :: i
   print*, "Mid Rossby Number with B Example:"

   ! Code Constants........................................
   g = 1.0_dp        ! gravitational constant
   theta = 1.3_dp    ! Used in generalized minmod limiter
   CFL = 0.45_dp

   ! Order of polynomial used..............................
   nmo = 3
   print*, "Number of moments:", nmo

   ! Domain................................................
   y0 = -20.0_dp
   yN = 20.0_dp

   ! BC type...............................................
   BCcase = 1 ! zero-extrapolation
   !BCcase = 2 ! periodic

   ! Output folder.........................................
   fdr = "Results/Mid_R_wB"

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

!==============================================================================

subroutine IC_U(y)
   use common_data
   integer :: i
   real(kind=dp) :: L,Umax
   real(kind=dp), dimension(0:n+1) :: y

   L = 1._dp
   Umax = 1.1_dp

   do i = 1,n

      ! Main variables.....................................
      U(1,i) = 1.0_dp
      U(2,i) = U(1,i)*Umax*( &
                  1.0_dp+dtanh(4.0_dp*y(i)/L+2.0_dp))&
                  *(1.0_dp-dtanh(4.0_dp*y(i)/L-2.0_dp))&
                  /((1.0_dp+dtanh(2.0_dp))**2)
      U(3,i) = 0.0_dp
      U(4,i) = 0.0_dp
      U(5,i) = 1.1_dp

      ! Moments............................................
      if (nmo == 1) then
         ! alpha_1
         U(6,i) = 0._dp
         ! beta_1
         U(7,i) = 3._dp/(4._dp*pi)
         ! gamma_1
         U(8,i) = 0.0_dp
         ! eta_1
         U(9,i) = 0._dp
      elseif (nmo == 2) then
         ! alpha_i
         U(6,i) = 0._dp
         U(7,i) = 0._dp
         ! beta_i
         U(8,i) = 3._dp/(4._dp*pi)
         U(9,i) = 0._dp
         ! gamma_i
         U(10,i) = 0._dp
         U(11,i) = 0._dp
         ! eta_i
         U(12,i) = 0._dp
         U(13,i) = 0._dp
      elseif (nmo == 3) then
         ! alpha_i
         U(6,i) = 0._dp
         U(7,i) = 0._dp
         U(8,i) = 0._dp
         ! beta_i
         U(9,i)  = 3._dp/(4._dp*pi)
         U(10,i) = 0._dp
         U(11,i) = 7._dp/(4._dp*pi**3)*(pi**2-15._dp)
         ! gamma_i
         U(12,i) = 0._dp
         U(13,i) = 0._dp
         U(14,i) = 0._dp
         ! eta_i
         U(15,i) = 0._dp
         U(16,i) = 0._dp
         U(17,i) = 0._dp
      endif
   enddo

   call ghost(ntot,U)

end subroutine IC_U

!==============================================================================

subroutine IC_Dm()
   use common_data
   integer :: i

   do i = 1,n
      Dm(1,i) = 0.0_dp !B = (hb)_y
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





