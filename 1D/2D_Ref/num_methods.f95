! General numerical methods not specific to SWMHD moment  
!  evolve - time evolution
!  flux_calc_y / flux_calc_z : numerical flux calculations

!==============================================================================

subroutine evolve(t,dt)
   use common_data
   integer :: i, j, vi
   real(kind=dp) :: t, dt, maxlamy, maxlamz
   real(kind=dp), dimension(5, 0:n+1, 0:m+1) :: S, pccu_val, Uold
   real(kind=dp), dimension(1, 0:n+1, 0:m+1) :: Dm_old


   ! Initialization........................................
   Uold(:,:,:)  = U(:,:,:)
   Dm_old(:,:,:) = Dm(:,:,:)

! 
! Stage 1 -------------------------------------------------------------
!
   ! Reconstruction
   call reconstruction()

   ! Wavespeeds
   call wavespeed_y(maxlamy)
   
   ! Compute y numerical fluxes
   call flux_calc_y()

   ! compute wc
   call wc_update2()

   ! compute z wavespeeds
   call wavespeed_z(maxlamz)

   ! compute z fluxes
   call flux_calc_z()

   ! CFL 
   dt = dmin1(dy*CFL/maxlamy, dz*CFL/(maxlamz+1.d-15))
   ! CFL of Kowalski paper
   !dt = dmin1(dy,dz)*CFL/(maxlamy+maxlamz)
   if (t+dt > Tf) dt = Tf-t

   ! PCCU Terms
   call noncons(pccu_val)

   ! Source Term
   call source(S)

   ! Advance in Time
   do i = 1,n
      do j = 1,m
         do vi = 1,5
            U(vi,i,j) = U(vi,i,j)&
                       -(Gy(vi,i,j)-Gy(vi,i-1,j))*dt/dy&
                       -(Hz(vi,i,j)-Hz(vi,i,j-1))*dt/dz& 
                       +dt*( S(vi,i,j) + pccu_val(vi,i,j) )
         enddo

         Dm(1,i,j) = Dm(1,i,j) &
               - (DmGy(1,i,j)-DmGy(1,i-1,j))*dt/dy&
               - (DmHz(1,i,j)-DmHz(1,i,j-1))*dt/dz
      enddo
   enddo

   ! BCs for U
   call ghost(5,U)
   call ghost(1,Dm)

! Uncomment goto for first order in time
!goto 100

!
! Stage 2 -------------------------------------------------------------
!
   call reconstruction()
   call wavespeed_y(maxlamy)
   call flux_calc_y()
   call wc_update2()
   call wavespeed_z(maxlamz)
   call flux_calc_z()
   call noncons(pccu_val)
   call source(S)

   ! Advance in Time
   do i = 1,n
      do j = 1,m
         do vi = 1,5
            U(vi,i,j) = 0.75_dp*Uold(vi,i,j) &
                       +0.25_dp*( U(vi,i,j)&
                        -(Gy(vi,i,j)-Gy(vi,i-1,j))*dt/dy&
                        -(Hz(vi,i,j)-Hz(vi,i,j-1))*dt/dz&
                        +dt*( S(vi,i,j) + pccu_val(vi,i,j) ) )
         enddo

         Dm(1,i,j) = 0.75_dp*Dm_old(1,i,j) &
                    +0.25_dp*( Dm(1,i,j)&
                     - (DmGy(1,i,j)-DmGy(1,i-1,j))*dt/dy&
                     - (DmHz(1,i,j)-DmHz(1,i,j-1))*dt/dz )
      enddo
   enddo
   call ghost(5,U)
   call ghost(1,Dm)

!
! Stage 3 -------------------------------------------------------------
!
   call reconstruction()
   call wavespeed_y(maxlamy)
   call flux_calc_y()
   call wc_update2()
   call wavespeed_z(maxlamz)
   call flux_calc_z()
   call noncons(pccu_val)                                                                      
   call source(S)

   ! Advance in Time
   do i = 1,n
      do j = 1,m
         do vi = 1,5
            U(vi,i,j) = Uold(vi,i,j)/3._dp &
                       +2._dp/3._dp*( U(vi,i,j)&
                        -(Gy(vi,i,j)-Gy(vi,i-1,j))*dt/dy&
                        -(Hz(vi,i,j)-Hz(vi,i,j-1))*dt/dz&
                        +dt*( S(vi,i,j) + pccu_val(vi,i,j) ) )
         enddo

         Dm(1,i,j) = Dm_old(1,i,j)/3._dp &
                    +2._dp/3._dp*( Dm(1,i,j)&
                     - (DmGy(1,i,j)-DmGy(1,i-1,j))*dt/dy&
                     - (DmHz(1,i,j)-DmHz(1,i,j-1))*dt/dz )
      enddo
   enddo
   call ghost(5,U)
   call ghost(1,Dm)

100 CONTINUE

   ! Uncomment to see magnitudes of ww/cc - this is a good stability check
   print*, "max(abs(ww)):",maxval(abs(ww))
   print*, "max(abs(cc)):",maxval(abs(cc))

end subroutine evolve

!==============================================================================

subroutine flux_calc_y()
   use common_data
   integer :: i, j, vi, i1
   real(kind=dp) :: Ustar, dU, DmGni, DmGsi1, vzi
   real(kind=dp), dimension(5) :: Gni, Gsi1

   ! Initialization 
   Gy(:,:,:) = 0._dp
   DmGy(:,:,:) = 0._dp

!
! y-direction ---------------------------------------------------------
!
   do i = 0,n
      do j = 1,m
         i1 = i+1
         ! calculate physical fluxes.......................
         call flux_eq_y(Un(:,i,j),  Gni)
         call flux_eq_y(Us(:,i1,j), Gsi1)

         ! Numerical fluxes................................
         if (ap(i,j) - am(i,j) < 1.d-14) then
            do vi = 1,5
               Gy(vi,i,j) = 0.5_dp*( Gni(vi)+Gsi1(vi) )
            enddo
         else
            do vi = 1,5
               Ustar = ( ap(i,j)*Us(vi,i1,j) - am(i,j)*Un(vi,i,j) &
                        -( Gsi1(vi)-Gni(vi) ) )/( ap(i,j) - am(i,j) )
               call minmod_2terms(Us(vi,i1,j)-Ustar,&
                  Ustar - Un(vi,i,j), dU)
               dU = 0.0_dp ! If you do not want the anti diffusion term

               Gy(vi,i,j) = ( ap(i,j)*Gni(vi) - am(i,j)*Gsi1(vi)&
                           +ap(i,j)*am(i,j)*( Us(vi,i1,j)-Un(vi,i,j) )&
                          )/( ap(i,j) - am(i,j) )
            enddo
         endif

         ! B derivative flux...............................
         if (i == 0 .and. BCcase == 1) then 
            vzi = ( Uu(3,1,j)/Uu(1,1,j)-Ud(3,1,j)/Ud(1,1,j) )/dz
         elseif (i == 0 .and. BCcase == 2) then 
            vzi = ( Uu(3,n,j)/Uu(1,n,j)-Ud(3,n,j)/Ud(1,n,j) )/dz
         else
            vzi = ( Uu(3,i,j)/Uu(1,i,j)-Ud(3,i,j)/Ud(1,i,j) )/dz
         endif
         call flux_bder_y(Un(:,i,j), Dmn(1,i,j), DmGni, ccn(i,j), vzi)

         if (i == n .and. BCcase == 1) then
            vzi = ( Uu(3,n,j)/Uu(1,n,j)-Ud(3,n,j)/Ud(1,n,j) )/dz
         elseif (i == n .and. BCcase == 2) then
            vzi = ( Uu(3,1,j)/Uu(1,1,j)-Ud(3,1,j)/Ud(1,1,j) )/dz
         else
            vzi = ( Uu(3,i1,j)/Uu(1,i1,j)-Ud(3,i1,j)/Ud(1,i1,j) )/dz
         endif
         call flux_bder_y(Us(:,i1,j), Dms(1,i1,j), DmGsi1, ccs(i1,j), vzi)

         ! Numerical flux for B derivative.................
         if (ap(i,j) - am(i,j) < 1.d-14) then
            DmGy(1,i,j) = 0.5*( DmGni + DmGsi1 )
         else
            DmGy(1,i,j) = ( ap(i,j)*DmGni - am(i,j)*DmGsi1&
                         +ap(i,j)*am(i,j)*( Dms(1,i1,j)-Dmn(1,i,j) ))&
                        /( ap(i,j) - am(i,j) )
         endif

      enddo
   enddo

end subroutine flux_calc_y

!==============================================================================

subroutine flux_calc_z()
   use common_data
   integer :: i, j, vi, j1
   real(kind=dp) :: Ustar, dU, DmHuj, DmHdj1, wyi
   real(kind=dp), dimension(5) :: Huj, Hdj1

   ! Initialization 
   Hz(:,:,:) = 0._dp
   DmHz(:,:,:) = 0._dp

! 
! zeta direction ------------------------------------------------------
!
   do i = 1,n
      do j = 0,m
         j1 = j+1
         ! calculate physical fluxes.......................
         call flux_eq_z(Uu(:,i,j), Huj, wwu(i,j), ccu(i,j))
         call flux_eq_z(Ud(:,i,j1), Hdj1, wwd(i,j1), ccd(i,j1)) 

         ! Numerical fluxes................................
         if (bp(i,j) - bm(i,j) < 1.d-14) then
            do vi = 1,5
               Hz(vi,i,j) = 0.5_dp*( Huj(vi)+Hdj1(vi) )
            enddo
         else
            do vi = 1,5
               Ustar = ( bp(i,j)*Ud(vi,i,j1) - bm(i,j)*Uu(vi,i,j) &
                        -( Hdj1(vi)-Huj(vi) ) )/( bp(i,j) - bm(i,j) )
               call minmod_2terms(Ud(vi,i,j1)-Ustar,&
                  Ustar - Uu(vi,i,j), dU)
               dU = 0.0_dp ! If you do not want the anti diffusion term

               Hz(vi,i,j) = ( bp(i,j)*Huj(vi) - bm(i,j)*Hdj1(vi)&
                           +bp(i,j)*bm(i,j)*( Ud(vi,i,j1)-Uu(vi,i,j) )&
                          )/( bp(i,j) - bm(i,j) )
            enddo
         endif

         ! B derivative flux...............................
         if (j == 0) then
            wyi = ( wwn(i,1)-wws(i,1) )/dy  
         else
            wyi = ( wwn(i,j)-wws(i,j) )/dy
         endif
         call flux_bder_z(Uu(:,i,j), Dmu(1,i,j), DmHuj, wwu(i,j), wyi)

         if (j == m) then
            wyi = ( wwn(i,m)-wws(i,m) )/dy
         else
            wyi = ( wwn(i,j1)-wws(i,j1) )/dy
         endif
         call flux_bder_z(Ud(:,i,j1), Dmd(1,i,j1), DmHdj1, wwd(i,j1), wyi) 

         ! Numerical flux for B derivative.................
         if (bp(i,j) - bm(i,j) < 1.d-14) then
            DmHz(1,i,j) = 0.5*( DmHuj + DmHdj1 )
         else
            DmHz(1,i,j) = ( bp(i,j)*DmHuj - bm(i,j)*DmHdj1&
                         +bp(i,j)*bm(i,j)*( Dmd(1,i,j1)-Dmu(1,i,j) ))&
                        /( bp(i,j) - bm(i,j) )
         endif

      enddo
   enddo

end subroutine flux_calc_z

!==============================================================================

