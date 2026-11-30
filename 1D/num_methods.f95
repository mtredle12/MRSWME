! General numerical methods not specific to SWMHD moment

!==============================================================================

! Advances simulation in time  with SSP RK3
subroutine evolve(t,dt)
   use common_data
   integer :: i, vi, im_true
   real(kind=dp) :: t, dt, maxlam
   real(kind=dp), dimension(ntot, 0:n+1) :: S, pccu_val

   ! Initialization........................................
   ! needed for SSP RK3
   Uold(:,:)  = U(:,:)
   Dm_old(:,:) = Dm(:,:)

   im_true = 0

! 
! Stage 1 -------------------------------------------------------------
!
   ! Reconstruction
   call reconstruction()

   ! Wavespeeds
   call wavespeed(maxlam)
   if (c_cellcount > 0) im_true = 1
   maxc_cellcount = max(maxc_cellcount, c_cellcount)

   ! CFL
   dt = dy*CFL/maxlam
   if (t+dt > Tf) dt = Tf-t

   ! Compute Numerical Fluxes
   call flux_calc()

   ! PCCU Terms
   call noncons(pccu_val)

   ! Source Term
   call source(S)

   ! Advance in Time
   do i = 1,n
      do vi = 1,ntot
         U(vi,i) = U(vi,i)-dt/dy*( Gy(vi,i)-Gy(vi,i-1) )&
                  +dt*( S(vi,i) + pccu_val(vi,i) )
      enddo
      Dm(1,i) = Dm(1,i)-dt/dy*( DmGy(1,i)-DmGy(1,i-1) )
   enddo

   ! BCs
   call ghost(ntot,U)
   call ghost(1,Dm)

!goto 100 ! Uncomment for first order in time

!
! Stage 2 -------------------------------------------------------------
!
   call reconstruction()
   call wavespeed(maxlam)
   if (c_cellcount > 0) im_true = 1
   maxc_cellcount = max(maxc_cellcount, c_cellcount)
   call flux_calc()
   call noncons(pccu_val)
   call source(S)

   ! Advance in Time
   do i = 1,n
      do vi = 1,ntot
         U(vi,i) = 0.75_dp*Uold(vi,i)&
                  +0.25_dp*( U(vi,i)-dt/dy*( Gy(vi,i)-Gy(vi,i-1) )&
                  +dt*( S(vi,i) + pccu_val(vi,i) ) )
      enddo
      Dm(1,i) = 0.75_dp*Dm_old(1,i)&
               +0.25_dp*(Dm(1,i)-dt/dy*( DmGy(1,i)-DmGy(1,i-1) ) )
   enddo

   ! BCs
   call ghost(ntot,U)
   call ghost(1,Dm)

!
! Stage 3 -------------------------------------------------------------
!
   call reconstruction()
   call wavespeed(maxlam)
   if (c_cellcount > 0) im_true = 1
   maxc_cellcount = max(maxc_cellcount, c_cellcount)
   call flux_calc()
   call noncons(pccu_val)
   call source(S)

   ! Advance in time
   do i = 1,n
      do vi = 1,ntot
         U(vi,i) = Uold(vi,i)/3._dp&
                  +2._dp*( U(vi,i)-dt/dy*( Gy(vi,i)-Gy(vi,i-1) )&
                  +dt*( S(vi,i) + pccu_val(vi,i) ) )/3._dp
      enddo
      Dm(1,i) = Dm_old(1,i)/3._dp&
               +2._dp*(Dm(1,i)-dt/dy*( DmGy(1,i)-DmGy(1,i-1) ) )/3._dp
   enddo

   call ghost(ntot,U)
   call ghost(1,Dm)

100 CONTINUE

   if (im_true == 1) t_imcount = t_imcount+1

end subroutine evolve

!==============================================================================

! Computes numerical fluxes
subroutine flux_calc()
   use common_data
   integer :: i, vi, i1
   real(kind=dp) :: Ustar, dU, DmGni, DmGsi1
   real(kind=dp), dimension(ntot) :: Gni, Gsi1

   ! Initialization
   Gy(:,:) = 0._dp
   DmGy(:,:) = 0._dp

   do i = 0,n  
      i1 = i+1
      ! calculate physical fluxes..........................
      call flux_eq(Un(:,i),  Gni)
      call flux_eq(Us(:,i1), Gsi1) 

      ! Numerical fluxes...................................
      if (ap(i) - am(i) < 1.d-14) then
         do vi = 1,ntot
            Gy(vi,i) = 0.5_dp*( Gni(vi)+Gsi1(vi) )
         enddo

      else
         do vi = 1,ntot
            Ustar = ( ap(i)*Us(vi,i1) - am(i)*Un(vi,i) &
                     -( Gsi1(vi)-Gni(vi) ) )/( ap(i) - am(i) )
            call minmod_2terms(Us(vi,i1)-Ustar,&
               Ustar - Un(vi,i), dU)
            dU = 0.0_dp ! If you do not want the anti diffusion term

            Gy(vi,i) = ( ap(i)*Gni(vi) - am(i)*Gsi1(vi)&
                        +ap(i)*am(i)*( Us(vi,i1)-Un(vi,i) )&
                       )/( ap(i) - am(i) )
         enddo
      endif

      ! B derivative flux..................................
      call flux_bder(Un(:,i),  Dmn(1,i),  DmGni) 
      call flux_bder(Us(:,i1), Dms(1,i1), DmGsi1) 

      ! Numerical flux for B derivative....................
      if (ap(i) - am(i) < 1.d-14) then
         DmGy(1,i) = 0.5*( DmGni + DmGsi1 )
      else
         DmGy(1,i) = ( ap(i)*DmGni - am(i)*DmGsi1&
                      +ap(i)*am(i)*( Dms(1,i1)-Dmn(1,i) ))&
                     /( ap(i) - am(i) )
      endif

   enddo
end subroutine flux_calc

!==============================================================================







