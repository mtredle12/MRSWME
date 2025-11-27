! Reconstruction File:
!  - minmod definitions
!  - Reconstruction of Variable vectors U, Dm

!==============================================================================

subroutine minmod(a,b,c,val)                                                                   
   implicit none
   integer,parameter ::dp=selected_real_kind(p=15)
   real(kind=dp) :: a, b, c, val 
   integer :: i
   if (a>0 .AND. c>0) then
      val = dmin1(a,b,c)
   elseif (a<0 .AND. c<0) then
      val = dmax1(a,b,c)
   else
      val=0.0_dp
   endif
end subroutine minmod

!==============================================================================

subroutine minmod_2terms(a,b,val)
   implicit none
   integer,parameter ::dp=selected_real_kind(p=15)
   real(kind=dp) :: a, b, c, val 
   integer :: i
   if (a>0 .AND. b>0) then
      val = dmin1(a,b)
   elseif (a<0 .AND. b<0) then
      val = dmax1(a,b)
   else
      val=0.0_dp
   endif
end subroutine minmod_2terms

!==============================================================================

subroutine reconstruction()
   use common_data
   integer :: i, vi
   real(kind=dp) :: sig, sl, sr, sm

   Un(:,:) = 0._dp
   Us(:,:) = 0._dp
   Dmn(:,:) = 0._dp
   Dms(:,:) = 0._dp

   ! Reconstruct Dm........................................
   ! magnetic field derivative
   do i = 1,n
      sl = Dm(1,i)-Dm(1,i-1)
      sr = Dm(1,i+1)-Dm(1,i)
      sm = 0.5_dp*( sl+sr )
      call minmod(theta*sl, sm, theta*sr, sig )

      Dmn(1,i) = Dm(1,i) + 0.5_dp*sig
      Dms(1,i) = Dm(1,i) - 0.5_dp*sig
   enddo
   call ghost_ns(1, Dmn, Dms)

   ! Reconstruct U.........................................
   ! For now, the reconstruction is of the conservative variables
   ! [h,hu,hv,ha,hb,halpha,hbeta,hgamma,heta]^T

   do vi = 1,ntot
      do i = 1,n
         sl = U(vi,i)-U(vi,i-1)
         sr = U(vi,i+1)-U(vi,i)
         sm = 0.5_dp*( sl+sr )
         call minmod(theta*sl, sm, theta*sr, sig )

         Un(vi,i) = U(vi,i) + 0.5_dp*sig
         Us(vi,i) = U(vi,i) - 0.5_dp*sig
      enddo
   enddo

   ! Reconstruct B field...................................
   ! hb in y direction for div-free constraint
   do i = 1,n
      Un(5,i) = U(5,i) + 0.5_dp*dy*Dm(1,i) !Dm(1,:) = (hb)_y
      Us(5,i) = U(5,i) - 0.5_dp*dy*Dm(1,i)
   enddo
   ! NOTE: do not need monotonicity in 1D since hb = const.

   call ghost_ns(ntot, Un, Us)

end subroutine reconstruction




