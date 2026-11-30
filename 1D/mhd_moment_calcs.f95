! This file has calculations specific to SW MHD moment equations
! Subroutines:
!     wavespeed - computes wave speeds of system
!     flux_eq - physical flux evaluations: F(U)
!     flux_bder - physical flux of B derivative evolution equation
!     jacmat - computes Jacobian matrix for wave speeds
!     noncons - computes nonconservative products
!     source - computes remaining source terms
!     coefs - Values for A, B, Gamma, Phi(1)

! Difference from old_mhd_specific_calcs:
!     Had error in derivation, had to adjust all terms with BB in them
!     Couple sign errors in jacobian

!==============================================================================

! Wavespeed calculations - NO LONGER TRIVIAL
subroutine wavespeed(maxlam)
   use common_data
   integer :: i, vi, info, j
   real(kind=dp) :: maxlam, a1p, a1m, a2p, a2m, tmpc
   real(kind=dp), dimension(ntot) :: ere, eim
   real(kind=dp), dimension(4*ntot) :: work
   real(kind=dp), dimension(ntot,ntot) :: Jac, evl, evr

   maxlam = 0._dp
   am(:) = 0._dp
   ap(:) = 0._dp

   c_cellcount = 0

   do i = 0,n
      tmpc = 0._dp
      ! Form Jacobian matrix - North
      call jacmat(Un(:,i), Jac)
      
      ! Compute Eigenvalues - North
      call dgeev('N','N',ntot, Jac, ntot, ere, eim, &
                 evl, ntot, evr, ntot,work,size(work),info)
      ! Check for complex eigenvalues
      ! Uncomment stop for it to kill simulation with any complex values
      ! Uncomment all 3 lines for 10^-8 tolerance on complex values
      if ( maxval(eim) > 1.d-15 ) then
         print*,"complex eigenvalues of Jacobian at i = ", i
         do vi = 1,ntot
            tmpc = dmax1(tmpc,abs(eim(vi)/ere(vi)))
            maxrelcplx = dmax1(maxrelcplx,tmpc)
         enddo
         print*, "max rel. complex part:", tmpc
         !if ( maxval(eim) > 1.d-8 ) then
         !   stop
         !endif
      endif

      ! Collect for wavespeeds
      a1p = maxval(ere)
      a1m = minval(ere)

      ! Form Jacobian matrix - South
      call jacmat(Us(:,i+1), Jac)

      ! Compute Eigenvalues - South
      call dgeev('N','N',ntot, Jac, ntot, ere, eim, &
                 evl, ntot, evr, ntot,work,size(work),info)
      ! Check for complex values - see north
      if ( maxval(eim) > 1.d-15 ) then
         tmpc = 0._dp
         print*,"complex eigenvalues of Jacobian at i = ", i
         do vi = 1,ntot
            tmpc = dmax1(tmpc,abs(eim(vi)/ere(vi)))
            maxrelcplx = dmax1(maxrelcplx,tmpc)
         enddo
         print*, "max rel. complex part:", tmpc
         !if ( maxval(eim) > 1.d-8 ) then
         !   stop
         !endif
      endif

      if (tmpc > 0._dp) c_cellcount = c_cellcount+1
      
      ! Collect for wavespeeds
      a2p = maxval(ere)
      a2m = minval(ere)

      ! Compute wavespeeds
      ap(i) = dmax1(a1p, a2p, 0._dp)
      am(i) = dmin1(a1m, a2m, 0._dp)

      ! Compute global largest wavespeed - for CFL
      maxlam = dmax1(maxlam, ap(i), -am(i))

   enddo

end subroutine wavespeed

!==============================================================================

! Physical fluxes - y direction
subroutine flux_eq(Ui,Gyi)
   use common_data
   integer :: vi, ll, nn, ai, bi, gi, ei
   real(kind=dp) :: ss
   real(kind=dp), dimension(ntot) :: Ui, Gyi, Unci

   do vi = 2,ntot
      Unci(vi) = Ui(vi)/Ui(1)
   enddo

!
! Original system fluxes ----------------------------------------------
!
   ! h flux
   Gyi(1) = Ui(3)

   ! hu flux
   Gyi(2) = Ui(3)*Unci(2) - Ui(5)*Unci(4)

   ! hv flux
   Gyi(3) = Ui(3)*Unci(3) - Ui(5)*Unci(5) + 0.5_dp*g*Ui(1)**2

   ! ha flux
   Gyi(4) = Ui(3)*Unci(4) - Ui(5)*Unci(2)

   ! hb flux
   Gyi(5) = 0._dp

!
! Moment adjustments --------------------------------------------------
!
   if (nmo > 0) then
      do vi = 1,nmo
         ai = 5+vi
         bi = ai+nmo ! ai accounts for vi changing
         gi = bi+nmo
         ei = gi+nmo

         ! hu flux adjustment
         Gyi(2) = Gyi(2) + ( Ui(bi)*Unci(ai) &
                         - Ui(ei)*Unci(gi) )/(2._dp*vi + 1._dp)

         ! hv flux adjustment
         Gyi(3) = Gyi(3) + ( Ui(bi)*Unci(bi) &
                         - Ui(ei)*Unci(ei) )/(2._dp*vi + 1._dp)

         ! ha flux adjustment
         Gyi(4) = Gyi(4) + ( Ui(bi)*Unci(gi) &
                         - Ui(ei)*Unci(ai) )/(2._dp*vi + 1._dp)

!
! Higher order term Fluxes --------------------------------------------
!
         ! h alpha_i fluxes
         ss = 0._dp
         do ll = 1,nmo
            do nn = 1,nmo
               ss = ss + AA(vi,ll,nn)*( Unci(ai-vi+ll)*Ui(bi-vi+nn) &
                                       -Unci(gi-vi+ll)*Ui(ei-vi+nn) )
            enddo
         enddo
         Gyi(ai) = Ui(bi)*Unci(2) + Ui(3)*Unci(ai) &
                 -Ui(ei)*Unci(4) - Ui(5)*Unci(gi) + ss


         ! h beta_i fluxes
         ss = 0._dp
         do ll = 1,nmo
            do nn = 1,nmo
               ss = ss + AA(vi,ll,nn)*( Unci(bi-vi+ll)*Ui(bi-vi+nn) &
                                       -Unci(ei-vi+ll)*Ui(ei-vi+nn) )
            enddo
         enddo
         Gyi(bi) = 2._dp*(Ui(bi)*Unci(3) - Ui(ei)*Unci(5) ) + ss


         ! h gamma_i fluxes
         ss = 0._dp
         do ll = 1,nmo
            do nn = 1,nmo
               ss = ss + AA(vi,ll,nn)*( Unci(gi-vi+ll)*Ui(bi-vi+nn) &
                                       -Unci(ai-vi+ll)*Ui(ei-vi+nn) )
            enddo
         enddo
         Gyi(gi) = Ui(bi)*Unci(4) + Ui(3)*Unci(gi) &
                 -Ui(ei)*Unci(2) - Ui(5)*Unci(ai) + ss


         ! h eta_i fluxes
         Gyi(ei) = 0._dp
      enddo
   endif

end subroutine flux_eq

!==============================================================================

subroutine flux_bder(Ui, Dmi, DmGi)
   use common_data
   real(kind=dp) :: Dmi, DmGi
   real(kind=dp), dimension(ntot) :: Ui

   ! Technically incorrect but Dm = 0 always
   DmGi = Dmi*Ui(3)/Ui(1)

end subroutine flux_bder

!==============================================================================

! Jacobian matrix calculation
subroutine jacmat(Ui, Jac)
   use common_data
   integer :: vi, ai, bi, gi, ei, ll, nn
   real(kind=dp) :: ss
   real(kind=dp), dimension(ntot) :: Ui, Unci
   real(kind=dp), dimension(ntot,ntot) :: Jac
   real(kind=dp), dimension(3) :: TV
   real(kind=dp), dimension(3,3) :: TM

   TM(:,:) = 0._dp   
   Jac(:,:) = 0._dp

   do vi = 2,ntot
      Unci(vi) = Ui(vi)/Ui(1)
   enddo

!
! Original SW MHD matrix ----------------------------------------------
!
   Jac(1,3) = 1._dp
   Jac(2,1:5) = (/ Unci(4)*Unci(5)-Unci(2)*Unci(3), Unci(3), &
                 Unci(2), -Unci(5), 0._dp /)
   Jac(3,1:5) = (/ g*Ui(1)-Unci(3)**2+Unci(5)**2, 0._dp, 2*Unci(3), &
                 0._dp, -Unci(5) /)
   Jac(4,1:5) = (/ Unci(5)*Unci(2)-Unci(4)*Unci(3), -Unci(5), &
                 Unci(4), Unci(3), 0._dp /)
   Jac(5,5) = Unci(3)

!
! Adding moment pieces ------------------------------------------------
!
   if (nmo > 0) then
      do vi = 1,nmo
         ai = 5+vi
         bi = ai+nmo ! ai accounts for vi changing
         gi = bi+nmo
         ei = gi+nmo
         ! Updating above defined matrix...................
         Jac(2,1) = Jac(2,1) - ( Unci(ai)*Unci(bi) &
                               - Unci(gi)*Unci(ei) )/(2._dp*vi+1._dp)
         Jac(3,1) = Jac(3,1) - ( Unci(bi)**2 - Unci(ei)**2 )/(2._dp*vi+1._dp)
         Jac(4,1) = Jac(4,1) - ( Unci(bi)*Unci(gi) &
                               - Unci(ai)*Unci(ei) )/(2._dp*vi+1._dp)
         Jac(2:5,5) = Jac(2:5,5) + PHIof1(vi) &
                                 *(/ Unci(gi), Unci(ei), Unci(ai), Unci(bi) /)

         ! dh---------------------------------------------------

         ! d (h alpha_i equation) / dh.....................
         ss = 0._dp
         do ll = 1,nmo
            do nn = 1,nmo
               ss = ss + (Unci(ai-vi+ll)*Unci(bi-vi+nn) &
                         -Unci(gi-vi+ll)*Unci(ei-vi+nn))*AA(vi,ll,nn)
            enddo
         enddo
         Jac(ai,1) = Unci(4)*Unci(ei)+Unci(5)*Unci(gi) &
                    -Unci(2)*Unci(bi)-Unci(3)*Unci(ai) &
                    -ss

         ! d (h beta_i equation) / dh......................
         ss = 0._dp
         do ll = 1,nmo
            do nn = 1,nmo
               ss = ss + (Unci(bi-vi+ll)*Unci(bi-vi+nn) &
                         -Unci(ei-vi+ll)*Unci(ei-vi+nn))*AA(vi,ll,nn)
            enddo
         enddo
         Jac(bi,1) = 2*(Unci(5)*Unci(ei)-Unci(3)*Unci(bi)) &
                    -ss

         ! d (h gamma_i equation) / dh.....................
         ss = 0._dp
         do ll = 1,nmo
            do nn = 1,nmo
               ss = ss + (Unci(gi-vi+ll)*Unci(bi-vi+nn) &
                         -Unci(ei-vi+ll)*Unci(ai-vi+nn))*AA(vi,ll,nn)
            enddo
         enddo
         Jac(gi,1) = Unci(5)*Unci(ai)+Unci(2)*Unci(ei) &
                    -Unci(4)*Unci(bi)-Unci(3)*Unci(gi) &
                    -ss

         ! d (h eta_i equation) / dh.......................
         ! Zero, do not need to update

         ! d(hu) -----------------------------------------------

         ! d (h alpha_i equation) / d(hu)..................
         Jac(ai,2) = Unci(bi)

         ! d (h beta_i equation) / d(hu)...................
         ! Zero, do not need to update

         ! d (h gamma_i equation) / d(hu)..................
         Jac(gi,2) = -Unci(ei)

         ! d (h beta_i equation) / d(hu)...................
         ! Zero, do not need to update

         ! d(hv) -----------------------------------------------

         ! d (h alpha_i equation) / d(hv)..................
         Jac(ai,3) = Unci(ai)

         ! d (h beta_i equation) / d(hv)...................
         Jac(bi,3) = 2._dp*Unci(bi)

         ! d (h gamma_i equation) / d(hv)..................
         Jac(gi,3) = Unci(gi)

         ! d (h eta_i equation) / d(hv)....................
         ! Zero, do not need to update

         ! d(ha) -----------------------------------------------

         ! d (h alpha_i equation) / d(ha)..................
         Jac(ai,4) = -Unci(ei)

         ! d (h beta_i equation) / d(ha)...................
         ! Zero, do not need to update

         ! d (h gamma_i equation) / d(ha)..................
         Jac(gi,4) = Unci(bi)

         ! d (h eta_i equation) / d(ha)....................
         ! Zero, do not need to update

         ! d(hb) -----------------------------------------------

         ! d (h alpha_i equation) / d(hb)..................
         do ll = 1,nmo
            TV(ll) = Unci(gi-vi+ll)*( 1._dp+GAM(vi,ll) )
         enddo

         Jac(ai,5) = -Unci(gi) + sum(TV)

         ! d (h beta_i equation) / d(hb)...................
         do ll = 1,nmo
            TV(ll) = Unci(ei-vi+ll)*( 1._dp+GAM(vi,ll) )
         enddo

         Jac(bi,5) = -2._dp*Unci(ei) + sum(TV)

         ! d (h gamma_i equation) / d(hb)...................

         do ll = 1,nmo
            TV(ll) = Unci(ai-vi+ll)*( 1._dp+GAM(vi,ll) )
         enddo

         Jac(gi,5) = -Unci(ai) + sum(TV)

         ! d (h eta_i equation) / d(hb).....................

         do ll = 1,nmo
            TV(ll) = Unci(bi-vi+ll)*( 1._dp+GAM(vi,ll) )
         enddo

         Jac(ei,5) = sum(TV)

         !d (h alpha_i) ----------------------------------------

         ! d(hu equation)/d(h alpha_i) ....................
         Jac(2,ai) = Unci(bi)/(2._dp*vi+1._dp)

         ! d(hv equation)/d(h alpha_i) ....................
         ! Zero, do not need to update

         ! d(ha equation)/d(h alpha_i) ....................
         Jac(4,ai) = -Unci(ei)/(2._dp*vi+1._dp)

         ! d(hb equation)/d(h alpha_i) ....................
         ! Zero, do not need to update

         ! d(h alpha_i equation)/d(h alpha_i) .............
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(ai,ai-vi+ll) = Jac(ai,ai-vi+ll) &
                                + AA(vi,ll,nn)*Unci(bi-vi+nn)
            enddo
            if (vi == ll) then 
               Jac(ai,ai-vi+ll) = Jac(ai,ai-vi+ll) + Unci(3)
            endif
         enddo

         ! d(h beta_i equation)/d(h alpha_i) ..............
         ! Zero, do not need to update

         ! d(h gamma_i equation)/d(h alpha_i) .............
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(gi,ai-vi+ll) = Jac(gi,ai-vi+ll) &
                                - AA(vi,ll,nn)*Unci(ei-vi+nn)
            enddo
            if (vi == ll) then
               Jac(gi,ai-vi+ll) = Jac(gi,ai-vi+ll) - Unci(5)
            endif
         enddo

         ! d(h eta_i equation)/d(h alpha_i) ...............
         ! Zero, do not need to update

         !d (h beta_i) -----------------------------------------

         ! d(hu equation)/d(h beta_i) .....................
         Jac(2,bi) = Unci(ai)/(2._dp*vi+1._dp)

         ! d(hv equation)/d(h beta_i) ..................... 
         Jac(3,bi) = 2._dp*Unci(bi)/(2._dp*vi+1._dp) 

         ! d(ha equation)/d(h beta_i) ..................... 
         Jac(4,bi) = Unci(gi)/(2._dp*vi+1._dp) 

         ! d(hb equation)/d(h beta_i) ..................... 
         ! Zero, do not need to update

         ! d(h alpha_i equation)/d(h beta_i) ..............
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(ai,bi-vi+ll) = Jac(ai,bi-vi+ll) &
                  + ( AA(vi,ll,nn)+BB(vi,ll,nn) )*Unci(ai-vi+nn)
            enddo
         enddo

         ! d(h beta_i equation)/d(h beta_i) ...............
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(bi,bi-vi+ll) = Jac(bi,bi-vi+ll) &
                  + ( 2._dp*AA(vi,ll,nn)+BB(vi,ll,nn) )*Unci(bi-vi+nn)
            enddo
            if (vi == ll) then
               Jac(bi,bi-vi+ll) = Jac(bi,bi-vi+ll) + Unci(3)
            endif
         enddo

         ! d(h gamma_i equation)/d(h beta_i) .............. 
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(gi,bi-vi+ll) = Jac(gi,bi-vi+ll) &
                  + ( AA(vi,ll,nn)+BB(vi,ll,nn) )*Unci(gi-vi+nn)
            enddo
         enddo

         ! d(h eta_i equation)/d(h beta_i) ................
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(ei,bi-vi+ll) = Jac(ei,bi-vi+ll) &
                                + BB(vi,ll,nn)*Unci(ei-vi+nn)
            enddo
            if (vi == ll) then
               Jac(ei,bi-vi+ll) = Jac(ei,bi-vi+ll) - Unci(5)
            endif
         enddo

         !d (h gamma_i) ----------------------------------------

         ! d(hu equation)/d(h gamma_i) ....................
         Jac(2,gi) = -Unci(ei)/(2._dp*vi+1._dp)

         ! d(hv equation)/d(h gamma_i) ....................
         ! Zero, do not need to update

         ! d(ha equation)/d(h gamma_i) ....................
         Jac(4,gi) = Unci(bi)/(2._dp*vi+1._dp)

         ! d(hb equation)/d(h gamma_i) ....................
         ! Zero, do not need to update

         ! d(h alpha_i equation)/d(h gamma_i) .............
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(ai,gi-vi+ll) = Jac(ai,gi-vi+ll) &
                                - AA(vi,ll,nn)*Unci(ei-vi+nn)
            enddo
            if (vi == ll) then
               Jac(ai,gi-vi+ll) = Jac(ai,gi-vi+ll) - Unci(5)
            endif
         enddo

         ! d(h beta_i equation)/d(h gamma_i) ..............
         ! Zero, do not need to update

         ! d(h gamma_i equation)/d(h gamma_i) .............
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(gi,gi-vi+ll) = Jac(gi,gi-vi+ll) &
                                + AA(vi,ll,nn)*Unci(bi-vi+nn)
            enddo
            if (vi == ll) then
               Jac(gi,gi-vi+ll) = Jac(gi,gi-vi+ll) + Unci(3)
            endif
         enddo

         ! d(h eta_i equation)/d(h gamma_i) ...............
         ! Zero, do not need to update

         !d (h eta_i) -----------------------------------------

         ! d(hu equation)/d(h eta_i) ......................
         Jac(2,ei) = -Unci(gi)/(2._dp*vi+1._dp)

         ! d(hv equation)/d(h eta_i) ......................
         Jac(3,ei) = -2._dp*Unci(ei)/(2._dp*vi+1._dp)

         ! d(ha equation)/d(h eta_i) ......................
         Jac(4,ei) = -Unci(ai)/(2._dp*vi+1._dp)

         ! d(hb equation)/d(h eta_i) ......................
         ! Zero, do not need to update

         ! d(h alpha_i equation)/d(h eta_i) ...............
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(ai,ei-vi+ll) = Jac(ai,ei-vi+ll) &
                  - ( AA(vi,ll,nn)+BB(vi,ll,nn) )*Unci(gi-vi+nn)
            enddo
         enddo

         ! d(h beta_i equation)/d(h eta_i) ................
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(bi,ei-vi+ll) = Jac(bi,ei-vi+ll) &
                  - ( 2._dp*AA(vi,ll,nn)+BB(vi,ll,nn) )*Unci(ei-vi+nn)
            enddo
            if (vi == ll) then
               Jac(bi,ei-vi+ll) = Jac(bi,ei-vi+ll) - Unci(5)
            endif
         enddo

         ! d(h gamma_i equation)/d(h eta_i) ...............
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(gi,ei-vi+ll) = Jac(gi,ei-vi+ll) &
                  - ( AA(vi,ll,nn)+BB(vi,ll,nn) )*Unci(ai-vi+nn)
            enddo
         enddo

         ! d(h eta_i equation)/d(h eta_i) .................
         do ll = 1,nmo
            do nn = 1,nmo
               Jac(ei,ei-vi+ll) = Jac(ei,ei-vi+ll) &
                                - BB(vi,ll,nn)*Unci(bi-vi+nn)
            enddo
            if (vi == ll) then
               Jac(ei,ei-vi+ll) = Jac(ei,ei-vi+ll) + Unci(3)
            endif
         enddo

      enddo
   endif

end subroutine jacmat

!==============================================================================

! Computes nonconservative product terms
subroutine noncons(pccu_val)
   use common_data
   integer :: i, vi, i1, ll, ai, bi, gi, ei, nn, ntmp
   real(kind=dp) :: hy, hphi_y, hpsi_y, hphi, hphin, hphis, tmp
   real(kind=dp), dimension(ntot,0:n+1) :: pccu_val, B, Bypsi
   real(kind=dp), dimension(4) :: tmp2
   real(kind=dp), dimension(0:n+1) :: aayp, aaym
   ! Computes the non-conservative products
   ! Computes exact integrals of (hphi)/h*(hpsi)_y 
   ! Note reconstructions come in here 

   ! Initialization 
   pccu_val(:,:) = 0._dp
   B(:,:) = 0._dp
   Bypsi(:,:) = 0._dp

   aaym(:) = 0._dp
   aayp(:) = 0._dp
!
! PCCU of zero moments ------------------------------------------------
!
   ! B Values---------------------------------------------------
   do vi = 2,5
      do i = 1,n
         hy = ( Un(1,i)-Us(1,i) )/dy
         ! psi = b
         hpsi_y = ( Un(5,i)-Us(5,i) )/dy
         
         if (vi == 2) then
            ! hu equation..................................
            !phi = -a
            hphi = -U(4,i)
            hphi_y = -( Un(4,i)-Us(4,i) )/dy

         elseif (vi == 3) then
            ! hv equation..................................
            ! phi = -b
            hphi = -U(5,i)  
            hphi_y = -( Un(5,i)-Us(5,i) )/dy

         elseif (vi == 4) then
            ! ha equation..................................
            ! phi = -u
            hphi = -U(2,i)
            hphi_y = -( Un(2,i)-Us(2,i) )/dy

         else
            ! hb equation..................................
            ! phi = -v
            hphi = -U(3,i)
            hphi_y = -( Un(3,i)-Us(3,i) )/dy
         endif

         if (dabs(hy)<1.d-10) then
            B(vi,i) = hphi/U(1,i)*hpsi_y*dy
         else
            B(vi,i) = hpsi_y/hy*( ( hphi - U(1,i)*hphi_y/hy )&
                     *dlog(Un(1,i)/Us(1,i)) + hphi_y*dy )
         endif
      enddo
   enddo

   ! Bypsi values ----------------------------------------------
   do vi = 2,5
      do i = 0,n
         i1 = i+1
         ! y derivatives here are now subtractions on either side of cell
         hy = Us(1,i1) - Un(1,i)
         hpsi_y = Us(5,i1) - Un(5,i)

         if (vi == 2) then
            ! hu equation..................................
            !phi = -a
            hphin = -Un(4,i)
            hphis = -Us(4,i1)
            hphi_y = -( Us(4,i1)-Un(4,i) )

         elseif (vi == 3) then
            ! hv equation..................................
            ! phi = -b
            hphin = -Un(5,i)
            hphis = -Us(5,i1)
            hphi_y = -( Us(5,i1)-Un(5,i) )

         elseif (vi == 4) then
            ! ha equation..................................
            ! phi = -u
            hphin = -Un(2,i)
            hphis = -Us(2,i1)
            hphi_y = -( Us(2,i1)-Un(2,i) )

         else
            ! hb equation..................................
            ! phi = -v
            hphin = -Un(3,i)
            hphis = -Us(3,i1)
            hphi_y = -( Us(3,i1)-Un(3,i) )
         endif

         if (dabs(hy)<1.d-10) then
            Bypsi(vi,i) = 0.5_dp*hpsi_y*(hphin+hphis)/Un(1,i)
         else
            Bypsi(vi,i) = hpsi_y/hy*( (hy*hphin - Un(1,i)*hphi_y)/hy &
                          *dlog(Us(1,i1)/Un(1,i))+hphi_y )
         endif

      enddo
   enddo

! 
! Adding moment pieces ------------------------------------------------
!

! Updating original 5 equations -------------------------------------
   
   ! B Values --------------------------------------------------
   if (nmo > 0) then 
      do vi = 2,5
         do i = 1,n
            ! computing hy, hpsi_y
            hy = ( Un(1,i)-Us(1,i) )/dy
            ! psi = b
            hpsi_y = ( Un(5,i)-Us(5,i) )/dy 

            tmp = 0._dp
            do ll = 1,nmo
               ai = 5+ll
               bi = ai+nmo ! ai accounts for vi changing
               gi = bi+nmo
               ei = gi+nmo
               
               ! Note this loop does the sum of phi_l
               if (vi == 2) then
                  ! hu equation............................
                  !phi = - gamma_l Phiof1(l)
                  hphi = -U(gi,i)*PHIof1(ll)
                  hphi_y = -( Un(gi,i)-Us(gi,i) )/dy*PHIof1(ll)

               elseif (vi == 3) then
                  ! hv equation............................
                  ! phi = -eta_l Phiof1(L)
                  hphi = -U(ei,i)*PHIof1(ll)
                  hphi_y = -( Un(ei,i)-Us(ei,i) )/dy*PHIof1(ll)

               elseif (vi == 4) then
                  ! ha equation............................
                  ! phi = -alpha_l Phiof1(L)
                  hphi = -U(ai,i)*PHIof1(ll)
                  hphi_y = -( Un(ai,i)-Us(ai,i) )/dy*PHIof1(ll)

               else
                  ! hb equation............................
                  ! phi = -beta_l Phiof1(L)
                  hphi = -U(bi,i)*PHIof1(ll)
                  hphi_y = -( Un(bi,i)-Us(bi,i) )/dy*PHIof1(ll)

               endif

               if (dabs(hy)<1.d-10) then
                  tmp = tmp + hphi/U(1,i)*hpsi_y*dy
               else
                  tmp = tmp + hpsi_y/hy*( ( hphi - U(1,i)*hphi_y/hy )&
                             *dlog(Un(1,i)/Us(1,i)) + hphi_y*dy )
               endif
            enddo

            B(vi,i) = B(vi,i)+tmp
         enddo
      enddo

   ! Bypsi values ----------------------------------------------
      do vi = 2,5
         do i = 0,n
            i1 = i+1
            ! computing hy, hpsi_y
            hy = Us(1,i1)-Un(1,i)
            ! psi = b
            hpsi_y = Us(5,i1)-Un(5,i)

            tmp = 0._dp
            do ll = 1,nmo
               ai = 5+ll
               bi = ai+nmo ! ai accounts for ll changing
               gi = bi+nmo
               ei = gi+nmo

               ! Note this loop does the sum of phi_l
               if (vi == 2) then
                  ! hu equation............................
                  !phi = - gamma_l Phiof1(l)
                  hphin = -Un(gi,i)*PHIof1(ll)
                  hphis = -Us(gi,i1)*PHIof1(ll)
                  hphi_y = -( Us(gi,i1)-Un(gi,i) )*PHIof1(ll)

               elseif (vi == 3) then
                  ! hv equation............................
                  ! phi = -eta_l Phiof1(L)
                  hphin = -Un(ei,i)*PHIof1(ll)
                  hphis = -Us(ei,i1)*PHIof1(ll)
                  hphi_y = -( Us(ei,i1)-Un(ei,i) )*PHIof1(ll)

               elseif (vi == 4) then
                  ! ha equation............................
                  ! phi = -alpha_l Phiof1(L)
                  hphin = -Un(ai,i)*PHIof1(ll)
                  hphis = -Us(ai,i1)*PHIof1(ll)
                  hphi_y = -( Us(ai,i1)-Un(ai,i) )*PHIof1(ll)

               else
                  ! hb equation............................
                  ! phi = -beta_l Phiof1(L)
                  hphin = -Un(bi,i)*PHIof1(ll)
                  hphis = -Us(bi,i1)*PHIof1(ll)
                  hphi_y = -( Us(bi,i1)-Un(bi,i) )*PHIof1(ll)

               endif
               
               if (dabs(hy)<1.d-10) then
                  tmp = tmp + 0.5_dp*hpsi_y*(hphin+hphis)/Un(1,i)
               else
                  tmp = tmp + hpsi_y/hy*( (hy*hphin &
                            - Un(1,i)*hphi_y)/hy &
                             *dlog(Us(1,i1)/Un(1,i))+hphi_y )
               endif
            enddo

            Bypsi(vi,i) = Bypsi(vi,i)+tmp
         enddo
      enddo

! For higher order terms --------------------------------------------

   ! B values --------------------------------------------------
      do vi = 1,nmo
         ai = 5+vi
         bi = ai+nmo ! ai accounts for vi changing
         gi = bi+nmo
         ei = gi+nmo
         do i = 1,n
   
            ! hy
            hy = ( Un(1,i)-Us(1,i) )/dy
            ! psi = b......................................
            hpsi_y = ( Un(5,i)-Us(5,i) )/dy

            tmp2(:) = 0._dp
            do ll = 1,nmo
               do ntmp = 1,4
                  if (ntmp == 1) then
                     ! halpha_i equation...................
                     !phi = - gamma_l Phiof1(l)
                     hphi = -U(gi-vi+ll,i)*(1._dp + GAM(vi,ll))
                     hphi_y = -( Un(gi-vi+ll,i)-Us(gi-vi+ll,i) )/dy&
                              *(1._dp + GAM(vi,ll) )

                  elseif (ntmp == 2) then
                     ! hbeta_i equation....................
                     ! phi = -eta_l Phiof1(L)
                     hphi = -U(ei-vi+ll,i)*(1._dp + GAM(vi,ll))
                     hphi_y = -( Un(ei-vi+ll,i)-Us(ei-vi+ll,i) )/dy&
                              *(1._dp + GAM(vi,ll) )

                  elseif (ntmp == 3) then
                     ! hgamma_i equation...................
                     ! phi = -alpha_l Phiof1(L)
                     hphi = -U(ai-vi+ll,i)*(1._dp + GAM(vi,ll))
                     hphi_y = -( Un(ai-vi+ll,i)-Us(ai-vi+ll,i) )/dy&
                              *(1._dp + GAM(vi,ll) )

                  else
                     ! heta_i equation.....................
                     ! phi = -beta_l Phiof1(L)
                     hphi = -U(bi-vi+ll,i)*(1._dp + GAM(vi,ll))
                     hphi_y = -( Un(bi-vi+ll,i)-Us(bi-vi+ll,i) )/dy&
                              *(1._dp + GAM(vi,ll) )

                  endif

                  if (dabs(hy)<1.d-10) then
                     tmp2(ntmp) = tmp2(ntmp) + hphi/U(1,i)*hpsi_y*dy
                  else
                     tmp2(ntmp) = tmp2(ntmp) + hpsi_y/hy&
                                *( ( hphi - U(1,i)*hphi_y/hy )&
                                *dlog(Un(1,i)/Us(1,i)) + hphi_y*dy )
                  endif 
               enddo
            enddo
            B(ai,i) = tmp2(1)
            B(bi,i) = tmp2(2)
            B(gi,i) = tmp2(3)
            B(ei,i) = tmp2(4) 

            ! psi = beta_i.................................
            do ll = 1,nmo
               hpsi_y = ( Un(bi-vi+ll,i)-Us(bi-vi+ll,i) )/dy

               tmp2(:) = 0._dp
               do nn = 1,nmo
                  do ntmp = 1,4
                     if (ntmp == 1) then
                        ! halpha_i equation...................
                        !phi = - alpha_l B +delta*u
                        hphi = -U(ai-vi+nn,i)*BB(vi,ll,nn)
                        hphi_y = -( Un(ai-vi+nn,i)-Us(ai-vi+nn,i) )/dy&
                                 *BB(vi,ll,nn) 
                        if (vi == ll .and. nn == 1) then
                           hphi = hphi+U(2,i)
                           hphi_y = hphi_y + ( Un(2,i)-Us(2,i) )/dy
                        endif

                     elseif (ntmp == 2) then
                        ! hbeta_i equation....................
                        !phi = - beta_l B +delta*v
                        hphi = -U(bi-vi+nn,i)*BB(vi,ll,nn)
                        hphi_y = -( Un(bi-vi+nn,i)-Us(bi-vi+nn,i) )/dy&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphi = hphi+U(3,i)
                           hphi_y = hphi_y + ( Un(3,i)-Us(3,i) )/dy
                        endif

                     elseif (ntmp == 3) then
                        ! hgamma_i equation...................
                        !phi = - gamma_l B +delta*a
                        hphi = -U(gi-vi+nn,i)*BB(vi,ll,nn)
                        hphi_y = -( Un(gi-vi+nn,i)-Us(gi-vi+nn,i) )/dy&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphi = hphi+U(4,i)
                           hphi_y = hphi_y + ( Un(4,i)-Us(4,i) )/dy
                        endif

                     else
                        ! heta_i equation.....................
                        !phi = - eta_l B +delta*b
                        hphi = -U(ei-vi+nn,i)*BB(vi,ll,nn)
                        hphi_y = -( Un(ei-vi+nn,i)-Us(ei-vi+nn,i) )/dy&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphi = hphi+U(5,i)
                           hphi_y = hphi_y + ( Un(5,i)-Us(5,i) )/dy
                        endif

                     endif

                     if (dabs(hy)<1.d-10) then
                        tmp2(ntmp) = tmp2(ntmp) + hphi/U(1,i)*hpsi_y*dy
                     else
                        tmp2(ntmp) = tmp2(ntmp) + hpsi_y/hy&
                                   *( ( hphi - U(1,i)*hphi_y/hy )&
                                   *dlog(Un(1,i)/Us(1,i)) + hphi_y*dy )
                     endif
                  enddo
               enddo
               B(ai,i) = B(ai,i) + tmp2(1)
               B(bi,i) = B(bi,i) + tmp2(2)
               B(gi,i) = B(gi,i) + tmp2(3)
               B(ei,i) = B(ei,i) + tmp2(4)

            enddo


            ! psi = eta_i..................................
            do ll = 1,nmo
               hpsi_y = ( Un(ei-vi+ll,i)-Us(ei-vi+ll,i) )/dy

               tmp2(:) = 0._dp
               do nn = 1,nmo
                  do ntmp = 1,4
                     if (ntmp == 1) then
                        ! halpha_i equation...................
                        !phi =  gamma_l B - delta*a
                        hphi = U(gi-vi+nn,i)*BB(vi,ll,nn)
                        hphi_y = ( Un(gi-vi+nn,i)-Us(gi-vi+nn,i) )/dy&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphi = hphi - U(4,i)
                           hphi_y = hphi_y - ( Un(4,i)-Us(4,i) )/dy
                        endif

                     elseif (ntmp == 2) then
                        ! hbeta_i equation....................
                        !phi =  eta_l B - delta*b
                        hphi = U(ei-vi+nn,i)*BB(vi,ll,nn)
                        hphi_y = ( Un(ei-vi+nn,i)-Us(ei-vi+nn,i) )/dy&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphi = hphi - U(5,i)
                           hphi_y = hphi_y - ( Un(5,i)-Us(5,i) )/dy
                        endif
                     elseif (ntmp == 3) then
                        ! hgamma_i equation...................
                        !phi =  alpha_l B - delta*u
                        hphi = U(ai-vi+nn,i)*BB(vi,ll,nn)
                        hphi_y = ( Un(ai-vi+nn,i)-Us(ai-vi+nn,i) )/dy&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphi = hphi - U(2,i)
                           hphi_y = hphi_y - ( Un(2,i)-Us(2,i) )/dy
                        endif

                     else
                        ! heta_i equation.....................
                        !phi = beta_l B - delta*v
                        hphi = U(bi-vi+nn,i)*BB(vi,ll,nn)
                        hphi_y = ( Un(bi-vi+nn,i)-Us(bi-vi+nn,i) )/dy&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphi = hphi - U(3,i)
                           hphi_y = hphi_y - ( Un(3,i)-Us(3,i) )/dy
                        endif

                     endif

                     if (dabs(hy)<1.d-10) then
                        tmp2(ntmp) = tmp2(ntmp) + hphi/U(1,i)*hpsi_y*dy
                     else
                        tmp2(ntmp) = tmp2(ntmp) + hpsi_y/hy&
                                   *( ( hphi - U(1,i)*hphi_y/hy )&
                                   *dlog(Un(1,i)/Us(1,i)) + hphi_y*dy )
                     endif
                  enddo
               enddo
               B(ai,i) = B(ai,i) + tmp2(1)
               B(bi,i) = B(bi,i) + tmp2(2)
               B(gi,i) = B(gi,i) + tmp2(3)
               B(ei,i) = B(ei,i) + tmp2(4)

            enddo
         enddo
      enddo

   ! Bypsi values ----------------------------------------------
      do vi = 1,nmo
         ai = 5+vi
         bi = ai+nmo ! ai accounts for vi changing
         gi = bi+nmo
         ei = gi+nmo
         do i = 0,n
            i1 = i+1

            ! hy
            hy = Us(1,i1) - Un(1,i)
            ! psi = b......................................
            hpsi_y = Us(5,i1) - Un(5,i)

            tmp2(:) = 0._dp
            do ll = 1,nmo
               do ntmp = 1,4
                  if (ntmp == 1) then
                     ! halpha_i equation...................
                     !phi = - gamma_l (1+Gam(l))
                     hphin = -Un(gi-vi+ll,i)*(1._dp + GAM(vi,ll))
                     hphis = -Us(gi-vi+ll,i1)*(1._dp + GAM(vi,ll))
                     hphi_y = -( Us(gi-vi+ll,i1)-Un(gi-vi+ll,i) )&
                              *(1._dp + GAM(vi,ll) )

                  elseif (ntmp == 2) then
                     ! hbeta_i equation....................
                     ! phi = -eta_l (1+Gam(l))
                     hphin = -Un(ei-vi+ll,i)*(1._dp + GAM(vi,ll))
                     hphis = -Us(ei-vi+ll,i1)*(1._dp + GAM(vi,ll))
                     hphi_y = -( Us(ei-vi+ll,i1)-Un(ei-vi+ll,i) )&
                              *(1._dp + GAM(vi,ll) )

                  elseif (ntmp == 3) then
                     ! hgamma_i equation...................
                     ! phi = -alpha_l (1+Gam(l))
                     hphin = -Un(ai-vi+ll,i)*(1._dp + GAM(vi,ll))
                     hphis = -Us(ai-vi+ll,i1)*(1._dp + GAM(vi,ll))
                     hphi_y = -( Us(ai-vi+ll,i1)-Un(ai-vi+ll,i) )&
                              *(1._dp + GAM(vi,ll) )

                  else
                     ! heta_i equation.....................
                     ! phi = -beta_l (1+Gam(l))
                     hphin = -Un(bi-vi+ll,i)*(1._dp + GAM(vi,ll))
                     hphis = -Us(bi-vi+ll,i1)*(1._dp + GAM(vi,ll))
                     hphi_y = -( Us(bi-vi+ll,i1)-Un(bi-vi+ll,i) )&
                              *(1._dp + GAM(vi,ll) )

                  endif

                  if (dabs(hy)<1.d-10) then
                     tmp2(ntmp) = tmp2(ntmp) &
                                 +0.5_dp*hpsi_y*(hphin+hphis)/Un(1,i)
                  else
                     tmp2(ntmp) = tmp2(ntmp) + hpsi_y/hy*( &
                                 (hy*hphin - Un(1,i)*hphi_y)/hy &
                                 *dlog(Us(1,i1)/Un(1,i))+hphi_y )
                  endif 
               enddo
            enddo
            Bypsi(ai,i) = tmp2(1)
            Bypsi(bi,i) = tmp2(2)
            Bypsi(gi,i) = tmp2(3)
            Bypsi(ei,i) = tmp2(4) 

            ! psi = beta_i.................................
            do ll = 1,nmo
               hpsi_y = Us(bi-vi+ll,i1)-Un(bi-vi+ll,i) 

               tmp2(:) = 0._dp
               do nn = 1,nmo
                  do ntmp = 1,4
                     if (ntmp == 1) then
                        ! halpha_i equation...................
                        !phi = - alpha_l B +delta*u
                        hphin = -Un(ai-vi+nn,i)*BB(vi,ll,nn)
                        hphis = -Us(ai-vi+nn,i1)*BB(vi,ll,nn)
                        hphi_y = -( Us(ai-vi+nn,i1)-Un(ai-vi+nn,i) )&
                                 *BB(vi,ll,nn) 
                        if (vi == ll .and. nn == 1) then
                           hphin = hphin+Un(2,i)  
                           hphis = hphis+Us(2,i1)
                           hphi_y = hphi_y + ( Us(2,i1)-Un(2,i) )
                        endif

                     elseif (ntmp == 2) then
                        ! hbeta_i equation....................
                        !phi = - beta_l B +delta*v
                        hphin = -Un(bi-vi+nn,i)*BB(vi,ll,nn)
                        hphis = -Us(bi-vi+nn,i1)*BB(vi,ll,nn)
                        hphi_y = -( Us(bi-vi+nn,i1)-Un(bi-vi+nn,i) )&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphin = hphin+Un(3,i)
                           hphis = hphis+Us(3,i1)
                           hphi_y = hphi_y + ( Us(3,i1)-Un(3,i) )
                        endif

                     elseif (ntmp == 3) then
                        ! hgamma_i equation...................
                        !phi = - gamma_l B +delta*a
                        hphin = -Un(gi-vi+nn,i)*BB(vi,ll,nn)
                        hphis = -Us(gi-vi+nn,i1)*BB(vi,ll,nn)
                        hphi_y = -( Us(gi-vi+nn,i1)-Un(gi-vi+nn,i) )&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphin = hphin+Un(4,i)
                           hphis = hphis+Us(4,i1)
                           hphi_y = hphi_y + ( Us(4,i1)-Un(4,i) )
                        endif

                     else
                        ! heta_i equation.....................
                        !phi = - eta_l B +delta*b
                        hphin = -Un(ei-vi+nn,i)*BB(vi,ll,nn)
                        hphis = -Us(ei-vi+nn,i1)*BB(vi,ll,nn)
                        hphi_y = -( Us(ei-vi+nn,i1)-Un(ei-vi+nn,i) )&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphin = hphin+Un(5,i)
                           hphis = hphis+Us(5,i1)
                           hphi_y = hphi_y + ( Us(5,i1)-Un(5,i) )
                        endif

                     endif

                     if (dabs(hy)<1.d-10) then
                        tmp2(ntmp) = tmp2(ntmp) &
                                    +0.5_dp*hpsi_y*(hphin+hphis)/Un(1,i)
                     else
                        tmp2(ntmp) = tmp2(ntmp) + hpsi_y/hy*( &
                                    (hy*hphin - Un(1,i)*hphi_y)/hy &
                                    *dlog(Us(1,i1)/Un(1,i))+hphi_y )
                     endif
                  enddo
               enddo
               Bypsi(ai,i) = Bypsi(ai,i) + tmp2(1)
               Bypsi(bi,i) = Bypsi(bi,i) + tmp2(2)
               Bypsi(gi,i) = Bypsi(gi,i) + tmp2(3)
               Bypsi(ei,i) = Bypsi(ei,i) + tmp2(4)

            enddo


            ! psi = eta_i..................................           
            do ll = 1,nmo
               hpsi_y = Us(ei-vi+ll,i1)-Un(ei-vi+ll,i)

               tmp2(:) = 0._dp
               do nn = 1,nmo
                  do ntmp = 1,4
                     if (ntmp == 1) then
                        ! halpha_i equation...................
                        !phi = gamma_l B - delta*a
                        hphin = Un(gi-vi+nn,i)*BB(vi,ll,nn)
                        hphis = Us(gi-vi+nn,i1)*BB(vi,ll,nn)
                        hphi_y = ( Us(gi-vi+nn,i1)-Un(gi-vi+nn,i) )&
                                 *BB(vi,ll,nn) 
                        if (vi == ll .and. nn == 1) then
                           hphin = hphin-Un(4,i)  
                           hphis = hphis-Us(4,i1)
                           hphi_y = hphi_y - ( Us(4,i1)-Un(4,i) )
                        endif

                     elseif (ntmp == 2) then
                        ! hbeta_i equation....................
                        !phi = eta_l B - delta*b
                        hphin = Un(ei-vi+nn,i)*BB(vi,ll,nn)
                        hphis = Us(ei-vi+nn,i1)*BB(vi,ll,nn)
                        hphi_y = ( Us(ei-vi+nn,i1)-Un(ei-vi+nn,i) )&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphin = hphin-Un(5,i)
                           hphis = hphis-Us(5,i1)
                           hphi_y = hphi_y - ( Us(5,i1)-Un(5,i) )
                        endif

                     elseif (ntmp == 3) then
                        ! hgamma_i equation...................
                        !phi = alpha_l B - delta*u
                        hphin = Un(ai-vi+nn,i)*BB(vi,ll,nn)
                        hphis = Us(ai-vi+nn,i1)*BB(vi,ll,nn)
                        hphi_y = ( Us(ai-vi+nn,i1)-Un(ai-vi+nn,i) )&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphin = hphin-Un(2,i)
                           hphis = hphis-Us(2,i1)
                           hphi_y = hphi_y - ( Us(2,i1)-Un(2,i) )
                        endif

                     else
                        ! heta_i equation.....................
                        !phi = beta_l B - delta*v
                        hphin = Un(bi-vi+nn,i)*BB(vi,ll,nn)
                        hphis = Us(bi-vi+nn,i1)*BB(vi,ll,nn)
                        hphi_y = ( Us(bi-vi+nn,i1)-Un(bi-vi+nn,i) )&
                                 *BB(vi,ll,nn)
                        if (vi == ll .and. nn == 1) then
                           hphin = hphin-Un(3,i)
                           hphis = hphis-Us(3,i1)
                           hphi_y = hphi_y - ( Us(3,i1)-Un(3,i) )
                        endif

                     endif

                     if (dabs(hy)<1.d-10) then
                        tmp2(ntmp) = tmp2(ntmp) &
                                    +0.5_dp*hpsi_y*(hphin+hphis)/Un(1,i)
                     else
                        tmp2(ntmp) = tmp2(ntmp) + hpsi_y/hy*( &
                                    (hy*hphin - Un(1,i)*hphi_y)/hy &
                                    *dlog(Us(1,i1)/Un(1,i))+hphi_y )
                     endif
                  enddo
               enddo
               Bypsi(ai,i) = Bypsi(ai,i) + tmp2(1)
               Bypsi(bi,i) = Bypsi(bi,i) + tmp2(2)
               Bypsi(gi,i) = Bypsi(gi,i) + tmp2(3)
               Bypsi(ei,i) = Bypsi(ei,i) + tmp2(4)

            enddo
         enddo
      enddo

   endif

! 
! Wavespeed pieces-----------------------------------------------------
!
   do i = 0,n 
      if ( (ap(i)-am(i))>1.d-8 ) then
         aayp(i) =  ap(i)/(ap(i)-am(i))
         aaym(i) = -am(i)/(ap(i)-am(i))
      else
         aayp(i) = 0.5_dp
         aaym(i) = 0.5_dp
      endif
   enddo

!
! Entire PCCU form-----------------------------------------------------
!
   do vi = 2,ntot
      do i = 1,n
         pccu_val(vi,i) = (B(vi,i)&
                           +aayp(i-1)*Bypsi(vi,i-1)+aaym(i)*Bypsi(vi,i)&
                          )/dy
      enddo
   enddo

end subroutine noncons

!==============================================================================

! Compute remaining source terms
subroutine source(S)
   use common_data
   integer :: i, vi, ai, bi
   real(kind=dp), dimension(ntot,0:n+1) :: S

   ! NOTE: Lake at Rest is preserved when u = v = 0
   S(:,:) = 0._dp
   do i = 0,n+1
      !i1 = i+1
      S(2,i) = f(i)*U(3,i)
      S(3,i) = -f(i)*U(2,i)-g*U(1,i)*(zn(i)-zs(i))/dy

      if (nmo > 0) then
         do vi =1,nmo
            ai = 5 + vi
            bi = ai+nmo

            S(ai,i) = f(i)*U(bi,i)
            S(bi,i) = -f(i)*U(ai,i)
         enddo

      endif
   enddo
end subroutine source

!==============================================================================

! Coefficients in fluxes/jacobian
subroutine coefs()
   use common_data

   ! AA Coefficients
   AA(1,1,:) = (/ 0._dp, 0.4_dp, 0._dp /)
   AA(1,2,:) = (/ 0.4_dp, 0._dp, 9._dp/35._dp /)
   AA(1,3,:) = (/ 0._dp, 9._dp/35._dp, 0._dp /)
   AA(2,1,:) = (/ 2._dp/3._dp, 0._dp, 3._dp/7._dp /)
   AA(2,2,:) = (/ 0._dp, 2._dp/7._dp, 0._dp /)
   AA(2,3,:) = (/ 3._dp/7._dp, 0._dp, 4._dp/21._dp /)
   AA(3,1,:) = (/ 0._dp, 0.6_dp, 0._dp /)
   AA(3,2,:) = (/ 0.6_dp, 0._dp, 4._dp/15._dp /)
   AA(3,3,:) = (/ 0._dp, 4._dp/15._dp, 0._dp /)

   ! BB Coefficients 
   BB(1,1,:) = (/ 0._dp, 0.2_dp, 0._dp /)
   BB(1,2,:) = (/ -0.2_dp, 0._dp, 3._dp/35._dp /)
   BB(1,3,:) = (/ 0._dp, -3._dp/35._dp, 0._dp /)
   BB(2,1,:) = (/ -1._dp, 0._dp, 3._dp/7._dp /)
   BB(2,2,:) = (/ 0._dp, -1._dp/7._dp, 0._dp /)
   BB(2,3,:) = (/ -2._dp/7._dp, 0._dp, -1._dp/21._dp /)
   BB(3,1,:) = (/ 0._dp, -1.2_dp, 0._dp /)
   BB(3,2,:) = (/ -0.8_dp, 0._dp, -2._dp/15._dp /)
   BB(3,3,:) = (/ 0._dp, -0.2_dp, 0._dp /)

   ! GAM Coefficients
   GAM(1,:) = (/ 1._dp, -3._dp, 1._dp /)
   GAM(2,:) = (/ 0._dp, 2._dp, -15._dp/7._dp /) 
   GAM(3,:) = (/ 0._dp, 0._dp, 3._dp /) 

   ! PHI of 1 calculations
   PHIof1(1) = -1._dp
   PHIof1(2) = 1._dp
   PHIof1(3) = -1._dp

end subroutine coefs

!==============================================================================
