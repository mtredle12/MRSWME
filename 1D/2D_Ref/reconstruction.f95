! This file has reconstruction calculations specific to SW MHD
! reference solution. 
! Subroutines included in this file are:
!     minmod
!     minmod_2terms
!     reconstruction - with reconstructions of Dm, U, ww, cc

!==============================================================================

subroutine minmod(a,b,c,val)
   integer,parameter ::dp=selected_real_kind(p=15)
   real(kind=dp) :: a, b, c, val
   integer :: i
   if (a>0 .AND. b>0 .AND. c>0) then
      val = dmin1(a,b,c)
   elseif (a<0 .AND. b<0 .AND. c<0) then
      val = dmax1(a,b,c)
   else
      val=0.0_dp
   endif
end subroutine minmod

!==============================================================================

subroutine minmod_2terms(a,b,val)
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
   integer :: i, j, vi
   real(kind=dp) :: sigy, sigz, sl, sr, sm
   real(kind=dp), dimension(0:n+1, 0:m+1) :: msig

   Un(:,:,:) = 0._dp
   Us(:,:,:) = 0._dp
   Uu(:,:,:) = 0._dp
   Ud(:,:,:) = 0._dp
   Dmn(:,:,:) = 0._dp
   Dms(:,:,:) = 0._dp
   Dmu(:,:,:) = 0._dp
   Dmd(:,:,:) = 0._dp

   wwn(:,:) = 0._dp
   wws(:,:) = 0._dp
   ccn(:,:) = 0._dp
   ccs(:,:) = 0._dp 

   msig(:,:) = 0._dp

   ! Reconstruct Dm........................................
   ! magnetic field derivative
   ! Currently: only doing Dm in y direction, uncertain if needed in z
   do i = 1,n
      do j = 1,m
         sl = Dm(1,i,j) - Dm(1,i-1,j)
         sr = Dm(1,i+1,j) - Dm(1,i,j)
         sm = 0.5_dp*(sl+sr)
         call minmod(theta*sl, sm, theta*sr, sigy )

         sl = Dm(1,i,j) - Dm(1,i,j-1)
         sr = Dm(1,i,j+1) - Dm(1,i,j)
         sm = 0.5_dp*(sl+sr)
         call minmod(theta*sl, sm, theta*sr, sigz )

         Dmn(1,i,j) = Dm(1,i,j) + 0.5_dp*sigy
         Dms(1,i,j) = Dm(1,i,j) - 0.5_dp*sigy
         Dmu(1,i,j) = Dm(1,i,j) + 0.5_dp*sigz
         Dmd(1,i,j) = Dm(1,i,j) - 0.5_dp*sigz
      enddo
   enddo
   call ghost_ewns(1,Dmn,Dms,Dmu,Dmd)

   ! Reconstruct U.........................................
   ! For now, reconstructing conservative variables
   do vi = 1,5
      do i = 1,n
         do j = 1,m
            ! If instead you want to reconstruct u, v instead of hu, hv
            ! Uncomment this piece
            ! NOTE: If you do this, it would not be consistent with 
            ! discretization of noncoservative products
            !if (vi == 2 .or. vi == 3) then
            !   sl = U(vi,i,j)/U(1,i,j) - U(vi,i-1,j)/U(1,i-1,j)
            !   sr = U(vi,i+1,j)/U(1,i+1,j) - U(vi,i,j)/U(1,i,j)
            !   sm = 0.5_dp*(sl+sr)
            !   call minmod(theta*sl, sm, theta*sr, sigy )

            !   sl = U(vi,i,j)/U(1,i,j) - U(vi,i,j-1)/U(1,i,j-1)
            !   sr = U(vi,i,j+1)/U(1,i,j+1) - U(vi,i,j)/U(1,i,j)
            !   sm = 0.5_dp*(sl+sr)
            !   call minmod(theta*sl, sm, theta*sr, sigz )

            !   Un(vi,i,j) = (U(vi,i,j)/U(1,i,j) + 0.5_dp*sigy)*Un(1,i,j)
            !   Us(vi,i,j) = (U(vi,i,j)/U(1,i,j) - 0.5_dp*sigy)*Us(1,i,j)
            !   Uu(vi,i,j) = (U(vi,i,j)/U(1,i,j) + 0.5_dp*sigz)*Uu(1,i,j)
            !   Ud(vi,i,j) = (U(vi,i,j)/U(1,i,j) - 0.5_dp*sigz)*Ud(1,i,j)

            !else
               sl = U(vi,i,j) - U(vi,i-1,j)
               sr = U(vi,i+1,j) - U(vi,i,j)
               sm = 0.5_dp*(sl+sr)
               call minmod(theta*sl, sm, theta*sr, sigy )

               sl = U(vi,i,j) - U(vi,i,j-1)
               sr = U(vi,i,j+1) - U(vi,i,j)
               sm = 0.5_dp*(sl+sr)
               call minmod(theta*sl, sm, theta*sr, sigz )

               Un(vi,i,j) = U(vi,i,j) + 0.5_dp*sigy
               Us(vi,i,j) = U(vi,i,j) - 0.5_dp*sigy
               Uu(vi,i,j) = U(vi,i,j) + 0.5_dp*sigz
               Ud(vi,i,j) = U(vi,i,j) - 0.5_dp*sigz
            !endif

         enddo
      enddo
   enddo

   ! Compute monotonicity..................................
   do i = 1,n
      do j = 1,m
         if ( dabs(Dm(1,i,j))>dy ) then
            ! compute minmod version of (hb)_y
            sl = U(5,i,j) - U(5,i-1,j)
            sr = U(5,i+1,j) - U(5,i,j)
            sm = 0.5_dp*(sl+sr)
            call minmod(theta*sl, sm, theta*sr, sigy )
            !compute magnetic field sigma
            if ( Dm(1,i,j)*sigy < 0._dp ) then
               msig(i,j) = 0._dp
            else
               msig(i,j) = dmin1( 1._dp, sigy/(dy*Dm(1,i,j)) )
            endif
         endif
      enddo
   enddo

   ! reconstruct w and C...................................
   ! Uses reconstruction of hw, hC then divides
   do i = 1,n 
      do j = 1,m
         ! w
         sl = U(1,i,j)*ww(i,j) - U(1,i-1,j)*ww(i-1,j)
         sr = U(1,i+1,j)*ww(i+1,j) - U(1,i,j)*ww(i,j)
         sm = 0.5_dp*(sl+sr)
         call minmod(theta*sl, sm, theta*sr, sigy )
!
!         ! collect ww_y
!         !ww_y(i,j) = sigy/dy
!         
!         Reconstruction of ww in y direction not needed, but this 
!         is how you would do it
!         sl = U(1,i,j)*ww(i,j) - U(1,i,j-1)*ww(i,j-1)
!         sr = U(1,i,j+1)*ww(i,j+1) - U(1,i,j)*ww(i,j)
!         sm = 0.5_dp*(sl+sr)
!         call minmod(theta*sl, sm, theta*sr, sigz )
!
         wwn(i,j) = (U(1,i,j)*ww(i,j) + 0.5_dp*sigy)/Un(1,i,j)
         wws(i,j) = (U(1,i,j)*ww(i,j) - 0.5_dp*sigy)/Us(1,i,j)
!         wwu(i,j) = (U(1,i,j)*ww(i,j) + 0.5_dp*sigz)/Uu(1,i,j)
!         wwd(i,j) = (U(1,i,j)*ww(i,j) - 0.5_dp*sigz)/Ud(1,i,j)
!
         !c
         sl = U(1,i,j)*cc(i,j) - U(1,i-1,j)*cc(i-1,j)
         sr = U(1,i+1,j)*cc(i+1,j) - U(1,i,j)*cc(i,j)
         sm = 0.5_dp*(sl+sr)
         call minmod(theta*sl, sm, theta*sr, sigy )

         ! collect cc_y
         !cc_y(i,j) = sigy/dy
         ! Again the commented out piece is an alternative for the 
         ! cc reconstruction, but we found this not as stable

!         sl = U(1,i,j)*cc(i,j) - U(1,i,j-1)*cc(i,j-1)
!         sr = U(1,i,j+1)*cc(i,j+1) - U(1,i,j)*cc(i,j)
!         sm = 0.5_dp*(sl+sr)
!         call minmod(theta*sl, sm, theta*sr, sigz )
!
!         ! hC_z = -hb_y
!         !sigz = - Dm(1,i,j)
         !if ( Dm(1,i,j)*sigz > 0._dp ) then
         !   msig(i,j) = 0._dp
         !else
         !   msig(i,j) = dmin1( msig(i,j), dabs(sigz/(dy*Dm(1,i,j))) )
         !   !print*, sigz, dy*Dm(1,i,j), i, j
         !endif
         !print*, msig(i,j), i, j
!
         ccn(i,j) = (U(1,i,j)*cc(i,j) + 0.5_dp*sigy)/Un(1,i,j)
         ccs(i,j) = (U(1,i,j)*cc(i,j) - 0.5_dp*sigy)/Us(1,i,j)
         ccu(i,j) = (U(1,i,j)*cc(i,j) - 0.5_dp*dy*msig(i,j)*Dm(1,i,j))/Un(1,i,j)
         ccd(i,j) = (U(1,i,j)*cc(i,j) + 0.5_dp*dy*msig(i,j)*Dm(1,i,j))/Us(1,i,j)
!
!         ccu(i,j) = (U(1,i,j)*cc(i,j) + 0.5_dp*sigz*msig(i,j))/Uu(1,i,j)
!         ccd(i,j) = (U(1,i,j)*cc(i,j) - 0.5_dp*sigz*msig(i,j))/Ud(1,i,j)
!
      enddo
   enddo
   call ghost_nsud_scalar(wwn, wws, wwu, wwd)
   call ghost_nsud_scalar(ccn, ccs, ccu, ccd)

   ! Reconstruct B field...................................
   ! still 1D, since no x direction
   ! only need to update y-direction reconstruction
   do i = 1,n
      do j = 1,m
         Un(5,i,j) = U(5,i,j) + 0.5_dp*dy*msig(i,j)*Dm(1,i,j) !Dm(1,:) = (hb)_y
         Us(5,i,j) = U(5,i,j) - 0.5_dp*dy*msig(i,j)*Dm(1,i,j)
      enddo
   enddo

   call ghost_ewns(5,Un,Us,Uu,Ud)

end subroutine reconstruction









