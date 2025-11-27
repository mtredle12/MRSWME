 ! Smooth bump ICs WITH
 !    - Magnetic Field
 !    - Bottom topography
 !    - Coriolis force

 !==============================================================================

 subroutine config()
    use common_data
   integer :: i
   print*, "Smooth Bump (with Z, f, B) Example:"

   ! nm_same = 1 if you want n=m, 0 otherwise
   nm_same = 0

   ! Code Constants........................................
   g = 1.0_dp        ! gravitational constant
   theta = 1.3_dp    ! Used in generalized minmod limiter
   CFL = 0.45_dp

   nmo = 1
   print*, "Number of Moments:", nmo  

   ! Domain................................................
   y0 = -1.0_dp
   yN = 1.0_dp

   ! BC type...............................................
   !BCcase = 1 ! zero-extrapolation
   BCcase = 2 ! periodic

   ! Output folder.........................................
   fdr = "Results/Smooth_Bump_wzf_wB"

   sponge_on = 0

   ! Final Times Recorded..................................
   TfVec(1) = 2._dp
   !TfVec(2) = 10._dp
   !TfVec(3) = 20._dp
   !TfVec(4) = 30._dp
   !TfVec(5) = 40._dp

   ! Folder vector
   fd(1) = "t2"
   !fd(2) = "t10"
   !fd(3) = "t20"
   !fd(4) = "t30"
   !fd(5) = "t40"

end subroutine config

! =============================================================================

subroutine IC_U(y,zeta)
   use common_data
   integer :: i
   real(kind=dp), dimension(0:n+1) :: y
   real(kind=dp), dimension(0:m+1) :: zeta

   do j = 1,m
      do i = 1,n
         ! Main variables...................................
         U(1,i,j) = 1._dp + dexp(3._dp*dcos(pi*(y(i)+0.5_dp))-4._dp )
         U(2,i,j) = 0._dp
         U(3,i,j) = 0.25_dp*U(1,i,j)
         U(4,i,j) = 0.0_dp
         U(5,i,j) = 0.4_dp

         ! Higher order terms..............................
         if (nmo == 1) then
            U(3,i,j) = U(3,i,j) - 0.25_dp*(1._dp-2._dp*zeta(j))*U(1,i,j)
            U(5,i,j) = U(5,i,j) - 0.4_dp*(1._dp-2._dp*zeta(j))!*U(1,i,j)
         elseif (nmo == 2) then
            U(3,i,j) = U(3,i,j) - 0.25_dp*&
                        (1._dp-6._dp*zeta(j)+6._dp*zeta(j)**2)*U(1,i,j)
            U(5,i,j) = U(5,i,j) - 0.4_dp*&
                        (1._dp-6._dp*zeta(j)+6._dp*zeta(j)**2)!*U(1,i,j)
         elseif (nmo == 3) then
            U(3,i,j) = U(3,i,j) -0.25_dp*(1._dp-12._dp*zeta(j)&
                                 +30._dp*zeta(j)**2-20._dp*zeta(j)**3)*U(1,i,j)
            U(5,i,j) = U(5,i,j) -0.4_dp*(1._dp-12._dp*zeta(j)&
                                 +30._dp*zeta(j)**2-20._dp*zeta(j)**3)!*U(1,i,j)
         endif

         ! Vertical coupling...............................
         ww(:,:) = 0._dp
         cc(:,:) = 0._dp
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

   B = 0.1_dp*dexp(-100._dp*(x)**2)
   
end subroutine Bottom

!==============================================================================

subroutine Coriolis(x,f)
   ! Must enter scalars for both x and f
   integer,parameter :: dp=selected_real_kind(p=15)
   real(kind=dp) :: f, x

   f =1.0_dp
   !f = x
   !f = dsin(0.5_dp*x*pi)

end subroutine Coriolis

!==============================================================================






