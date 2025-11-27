! This file has calculations specific to SW MHD Moment                                                            
! Subroutines included in this file are:
!     wavespeed_y/wavespeed_z - computes ap, am, bp, bm
!     flux_eq_y - calculates NW fluxes for U
!     flux_eq_z - calculates UD fluxes for U
!     flux_B_der_y - computes NW fluxes for Dm
!     flux_B_der_z - computes UD fluxes for Dm
!     noncons - Nonconservative products
!     source - source term for MHD numerical system 

!==============================================================================

! wavespeeds in y
subroutine wavespeed_y(maxlamy)
   use common_data
   integer :: i, j, i1
   real(kind=dp) :: maxlamy, a1, a2, cn, cs

   maxlamy = 0._dp

   ! y direction wavespeeds................................
   do i = 0,n
      do j = 1,m
         i1 = i+1

         cn = dsqrt( (Un(5,i,j)/Un(1,i,j))**2 + g*Un(1,i,j) )
         cs = dsqrt( (Us(5,i1,j)/Us(1,i1,j))**2 + g*Us(1,i1,j) )

         a1 = Un(3,i,j)/Un(1,i,j) + cn
         a2 = Us(3,i1,j)/Us(1,i1,j) + cs
         ap(i,j) = dmax1(a1, a2, 0._dp)

         a1 = Un(3,i,j)/Un(1,i,j) - cn
         a2 = Us(3,i1,j)/Us(1,i1,j) - cs
         am(i,j) = dmin1(a1, a2, 0._dp)

         maxlamy = dmax1( maxlamy, ap(i,j), -am(i,j) )
      enddo
   enddo

end subroutine wavespeed_y


!==============================================================================

! wavespeeds in z
subroutine wavespeed_z(maxlamz)
   use common_data
   integer :: i, j, j1
   real(kind=dp) :: b1, b2, maxlamz

   maxlamz = 0._dp

   ! z direction wavespeeds................................
   do i = 1,n
      do j = 0,m
         j1 = j+1

         b1 = wwu(i,j) + dabs(ccu(i,j))
         b2 = wwd(i,j1) + dabs(ccd(i,j1))
         bp(i,j) = dmax1(b1, b2, 0._dp)
         !bp(i,j) = ww(i,j)+cc(i,j)

         b1 = wwu(i,j) - dabs(ccu(i,j))
         b2 = wwd(i,j1) - dabs(ccd(i,j1))
         bm(i,j) = dmin1(b1, b2, 0._dp)
         !bm(i,j) = ww(i,j) - cc(i,j)

         maxlamz = dmax1( maxlamz, bp(i,j), -bm(i,j) )
      enddo
   enddo   

end subroutine wavespeed_z

!==============================================================================

subroutine flux_eq_y(Ui, Gyi)
   use common_data
   integer :: vi
   real(kind=dp), dimension(5) :: Ui, Gyi, Unci

   do vi = 2,5
      Unci(vi) = Ui(vi)/Ui(1)
   enddo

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

end subroutine flux_eq_y

!==============================================================================

subroutine flux_eq_z(Ui, Hzi, wwi, cci)
   use common_data
   real(kind=dp) :: wwi, cci
   real(kind=dp), dimension(5) :: Ui, Hzi, Unci


   ! h flux
   Hzi(1) = Ui(1)*wwi

   ! hu flux
   Hzi(2) = Ui(2)*wwi - Ui(4)*cci

   ! hv flux
   Hzi(3) = Ui(3)*wwi - Ui(5)*cci

   ! ha flux
   Hzi(4) = Ui(4)*wwi - Ui(2)*cci

   ! hb flux
   Hzi(5) = Ui(5)*wwi - Ui(3)*cci

end subroutine flux_eq_z

!==============================================================================

subroutine flux_bder_y(Ui, Dmi, DmGi, cci, vzi)
   use common_data
   real(kind=dp) :: Dmi, DmGi, cci, vzi
   real(kind=dp), dimension(5) :: Ui

   DmGi = Dmi*Ui(3)/Ui(1)-Ui(1)*cci*vzi

end subroutine flux_bder_y

!==============================================================================

subroutine flux_bder_z(Ui, Dmi, DmGi, wwi, wyi)
   use common_data
   real(kind=dp) :: Dmi, DmGi, wwi, wyi
   real(kind=dp), dimension(5) :: Ui

   DmGi = Dmi*wwi+Ui(5)*wyi

end subroutine flux_bder_z 

!==============================================================================

subroutine noncons(pccu_val)
   use common_data
   integer :: i, j, i1, j1, vi
   real(kind=dp) :: hy, hphi_y, hpsi_y, hphin, hphis
   real(kind=dp), dimension(5,0:n+1,0:m+1) :: pccu_val, By, Bz, Bypsi, Bzpsi
   real(kind=dp), dimension(0:n+1,0:m+1) :: aaym, aayp, bbzm, bbzp
   ! Computes the non-conservative products
   ! Computes exact integrals of (hphi)/h*(hpsi)_y
   ! Note reconstructions come in here

   ! NOTE - z part uses same naming as y part for sake of 
   ! not creating new variables

   ! Initialization
   pccu_val(:,:,:) = 0._dp
   By(:,:,:) = 0._dp
   Bz(:,:,:) = 0._dp
   Bypsi(:,:,:) = 0._dp
   Bzpsi(:,:,:) = 0._dp

   aayp(:,:) = 0._dp
   aaym(:,:) = 0._dp
   bbzp(:,:) = 0._dp
   bbzm(:,:) = 0._dp 

! 
! y direction ---------------------------------------------------------
!
   ! B Values --------------------------------------------------
   do vi = 2,5
      do i = 1,n
         do j = 1,m
            hy = ( Un(1,i,j)-Us(1,i,j) )/dy
            ! psi = b
            hpsi_y = ( Un(5,i,j)-Us(5,i,j) )/dy

            if (vi == 2) then
               ! hu equation..................................
               !phi = -a
               hphi = -U(4,i,j)
               hphi_y = -( Un(4,i,j)-Us(4,i,j) )/dy

            elseif (vi == 3) then
               ! hv equation..................................
               ! phi = -b
               hphi = -U(5,i,j)
               hphi_y = -( Un(5,i,j)-Us(5,i,j) )/dy

            elseif (vi == 4) then
               ! ha equation..................................
               ! phi = -u
               hphi = -U(2,i,j)
               hphi_y = -( Un(2,i,j)-Us(2,i,j) )/dy

            else
               ! hb equation..................................
               ! phi = -v
               hphi = -U(3,i,j)
               hphi_y = -( Un(3,i,j)-Us(3,i,j) )/dy
            endif

            if (dabs(hy)<1.d-10) then
               By(vi,i,j) = hphi/U(1,i,j)*hpsi_y*dy
            else
               By(vi,i,j) = hpsi_y/hy*( ( hphi - U(1,i,j)*hphi_y/hy )&
                        *dlog(Un(1,i,j)/Us(1,i,j)) + hphi_y*dy )
            endif

         enddo
      enddo
   enddo

   ! Bypsi Values ----------------------------------------------
   do vi = 2,5
      do i = 0,n
         i1 = i+1
         do j = 1,m
            hy = Us(1,i1,j)-Un(1,i,j)
            ! psi = b
            hpsi_y = Us(5,i1,j)-Un(5,i,j)

            if (vi == 2) then
               ! hu equation..................................
               !phi = -a
               hphin = -Un(4,i,j)
               hphis = -Us(4,i1,j)
               hphi_y = -( Us(4,i1,j)-Un(4,i,j) )

            elseif (vi == 3) then
               ! hv equation..................................
               ! phi = -b
               hphin = -Un(5,i,j)
               hphis = -Us(5,i1,j)
               hphi_y = -( Us(5,i1,j)-Un(5,i,j) )

            elseif (vi == 4) then
               ! ha equation..................................
               ! phi = -u
               hphin = -Un(2,i,j)
               hphis = -Us(2,i1,j)
               hphi_y = -( Us(2,i1,j)-Un(2,i,j) )

            else
               ! hb equation..................................
               ! phi = -v
               hphin = -Un(3,i,j)
               hphis = -Us(3,i1,j)
               hphi_y = -( Us(3,i1,j)-Un(3,i,j) )
            endif

            if (dabs(hy)<1.d-10) then
               Bypsi(vi,i,j) = 0.5_dp*hpsi_y*(hphin+hphis)/Un(1,i,j)
            else
               Bypsi(vi,i,j) = hpsi_y/hy*( (hy*hphin - Un(1,i,j)*hphi_y)/hy &
                             *dlog(Us(1,i1,j)/Un(1,i,j))+hphi_y )
            endif

         enddo
      enddo
   enddo

!
! zeta direction ------------------------------------------------------
!

   ! NOTE AGAIN:
   ! use same naming convention as y direction
   
   ! B Values --------------------------------------------------
   do vi = 2,5
      do i = 1,n
         do j = 1,m
            hy = ( Uu(1,i,j)-Ud(1,i,j) )/dz
            ! psi = b
            hpsi_y = ( Uu(1,i,j)*ccu(i,j)-Ud(1,i,j)*ccd(i,j) )/dz

            if (vi == 2) then
               ! hu equation..................................
               !phi = -a
               hphi = -U(4,i,j)
               hphi_y = -( Uu(4,i,j)-Ud(4,i,j) )/dz

            elseif (vi == 3) then
               ! hv equation..................................
               ! phi = -b
               hphi = -U(5,i,j)
               hphi_y = -( Uu(5,i,j)-Ud(5,i,j) )/dz

            elseif (vi == 4) then
               ! ha equation..................................
               ! phi = -u
               hphi = -U(2,i,j)
               hphi_y = -( Uu(2,i,j)-Ud(2,i,j) )/dz

            else
               ! hb equation..................................
               ! phi = -v
               hphi = -U(3,i,j)
               hphi_y = -( Uu(3,i,j)-Ud(3,i,j) )/dz
            endif

            if (dabs(hy)<1.d-10) then
               Bz(vi,i,j) = hphi/U(1,i,j)*hpsi_y*dz
            else
               Bz(vi,i,j) = hpsi_y/hy*( ( hphi - U(1,i,j)*hphi_y/hy )&
                        *dlog(Uu(1,i,j)/Ud(1,i,j)) + hphi_y*dz )
            endif

         enddo
      enddo
   enddo

   ! Bzpsi Values ----------------------------------------------
   do vi = 2,5
      do i = 1,n
         do j = 0,m
            j1 = j+1
            hy = Ud(1,i,j1)-Uu(1,i,j)
            ! psi = b
            hpsi_y = Ud(1,i,j1)*ccd(i,j1)-Uu(1,i,j)*ccu(i,j)

            if (vi == 2) then
               ! hu equation..................................
               !phi = -a
               hphin = -Uu(4,i,j)
               hphis = -Ud(4,i,j1)
               hphi_y = -( Ud(4,i,j1)-Uu(4,i,j) )

            elseif (vi == 3) then
               ! hv equation..................................
               ! phi = -b
               hphin = -Uu(5,i,j)
               hphis = -Ud(5,i,j1)
               hphi_y = -( Ud(5,i,j1)-Uu(5,i,j) )

            elseif (vi == 4) then
               ! ha equation..................................
               ! phi = -u
               hphin = -Uu(2,i,j)
               hphis = -Ud(2,i,j1)
               hphi_y = -( Ud(2,i,j1)-Uu(2,i,j) )

            else
               ! hb equation..................................
               ! phi = -v
               hphin = -Uu(3,i,j)
               hphis = -Ud(3,i,j1)
               hphi_y = -( Ud(3,i,j1)-Uu(3,i,j) )
            endif

            if (dabs(hy)<1.d-10) then
               Bzpsi(vi,i,j) = 0.5_dp*hpsi_y*(hphin+hphis)/Uu(1,i,j)
            else
               Bzpsi(vi,i,j) = hpsi_y/hy*( (hy*hphin - Uu(1,i,j)*hphi_y)/hy &
                             *dlog(Ud(1,i,j1)/Uu(1,i,j))+hphi_y )
            endif

         enddo
      enddo
   enddo

!
! Wavespeed pieces-----------------------------------------------------
!
   do i = 0,n
      do j = 1,m
         if ( (ap(i,j)-am(i,j))>1.d-12 ) then
            aayp(i,j) = ap(i,j)/(ap(i,j)-am(i,j))
            aaym(i,j) = -am(i,j)/(ap(i,j)-am(i,j))
         else
            aayp(i,j) = 0.5_dp
            aaym(i,j) = 0.5_dp
         endif
      enddo
   enddo

   do i = 1,n
      do j = 0,m
         if ( (bp(i,j)-bm(i,j))>1.d-12 ) then
            bbzp(i,j) = bp(i,j)/(bp(i,j)-bm(i,j))
            bbzm(i,j) = -bm(i,j)/(bp(i,j)-bm(i,j))
         else
            bbzp(i,j) = 0.5_dp
            bbzm(i,j) = 0.5_dp
         endif
      enddo                                                                                                   
   enddo

! 
! Entire PCCU form ----------------------------------------------------
!
   do vi = 2,5                                                                                            
      do i = 1,n
         do j = 1,m
            pccu_val(vi,i,j) = (By(vi,i,j) + aayp(i-1,j)*Bypsi(vi,i-1,j)&
                                           + aaym(i,j)*Bypsi(vi,i,j))/dy &
                              +(Bz(vi,i,j) + bbzp(i,j-1)*Bzpsi(vi,i,j-1)&
                                           + bbzm(i,j)*Bzpsi(vi,i,j))/dz
         enddo
      enddo
   enddo


end subroutine noncons

!==============================================================================

subroutine source(S)
   use common_data
   integer :: i, j
   real(kind=dp), dimension(5,0:n+1,0:m+1) :: S

   ! NOTE: Lake at Rest is preserved when u = v = 0
   S(:,:,:) = 0._dp
   do i = 1,n
      do j = 1,m
         S(2,i,j) = f(i)*U(3,i,j)
         S(3,i,j) = -f(i)*U(2,i,j)-g*U(1,i,j)*(zn(i)-zs(i))/dy
      enddo
   enddo
end subroutine source

!==============================================================================

subroutine wc_update()
   use common_data
   integer :: i, j, k
   real(kind=dp) :: hb_y
   real(kind=dp), dimension(0:n+1) :: hvavg_y, hbavg_y

   ! Initialize
   ww(:,:) = 0._dp
   cc(:,:) = 0._dp
   hvavg_y(:) = 0._dp
   hbavg_y(:) = 0._dp

   ! Compute average values of (hv_m)_y 
   do i = 1,n
      do j = 1,m
         hvavg_y(i) = hvavg_y(i) + ( Gy(1,i,j)-Gy(1,i-1,j) )*dz
         !hb_y = 0.5_dp*( Us(5,i+1,j)+Un(5,i,j) &
         !               -Us(5,i,j)-Un(5,i-1,j) )/dy
         !hb_y = Dm(1,i,j)
         !hbavg_y(i) = hbavg_y(i) + hb_y/m
      enddo
   enddo

   ! compute w and c
   do i = 1,n
      do j = 1,m
         ! w calculation...................................
         do k = 1,j
            ww(i,j) = ww(i,j) &
                     -dz/dy*( Gy(1,i,k)-Gy(1,i-1,k) - hvavg_y(i)&
                     )/U(1,i,j)!(0.5_dp*(Un(1,i,j)+Us(1,i+1,j)))
         enddo

         ! c calculation...................................
         !hb_y = 0.5_dp*( Us(5,i+1,j)+Un(5,i,j) &
         !               -Us(5,i,j)-Un(5,i-1,j) )/dy
         hb_y  = Dm(1,i,j)

         do k = 1,j
            !cc(i,j) = cc(i,j) - dz*(hb_y-hbavg_y(i))/U(1,i,j)
            cc(i,j) = cc(i,j) - dz*(hb_y)/U(1,i,j)!(0.5_dp*(Un(1,i,j)+Us(1,i+1,j)))
         enddo
         !if ( dabs(ww(i,j)) < 1.d-15 ) ww(i,j) = 0._dp
         !if ( dabs(cc(i,j)) < 1.d-15 ) cc(i,j) = 0._dp 
      enddo
   enddo
   call ghost_scalar(ww)
   call ghost_scalar(cc)

end subroutine wc_update

!==============================================================================

subroutine wc_update2()                                                                                        
   use common_data
   integer :: i, j, k, i1
   real(kind=dp) :: hb_y, Gt, Gtm1, hv_y, hb_y1
   real(kind=dp), dimension(0:n+1) :: hvavg_y, hbavg_y

   ! Initialize
   wwu(:,:) = 0._dp
   wwd(:,:) = 0._dp
   ww(:,:) = 0._dp
   ccu(:,:) = 0._dp
   ccd(:,:) = 0._dp
   cc(:,:) = 0._dp
   hvavg_y(:) = 0._dp
   hbavg_y(:) = 0._dp

   ! Compute average values of (hv_m)_y 
   do i = 1,n
      do j = 1,m
         i1 = i+1
         hv_y = ( Gy(1,i,j)-Gy(1,i-1,j) )/dy
         !hv_y = ( Un(3,i,j) - Us(3,i,j) )/dy
         hvavg_y(i) = hvavg_y(i) + hv_y*dz
         !hvavg_y(i) = hvavg_y(i) + 0.5_dp*( U(3,i+1,j)-U(3,i-1,j) )*dz/dy  
         !hb_y = 0.5_dp*( Us(5,i+1,j)+Un(5,i,j) &
         !               -Us(5,i,j)-Un(5,i-1,j) )/dy
         !hb_y = Dm(1,i,j)
         !call minmod(theta*U(5,i,j)-U(5,i-1,j),&
         !            0.5_dp*(U(5,i+1,j)-U(5,i-1,j)),&
         !            theta*U(5,i+1,j)-U(5,i,j), hb_y)
         !hb_y = hb_y/dy
         hb_y = ( Un(5,i,j) - Us(5,i,j) )/dy

         !Gt = ( ap(i,j)*Un(5,i,j) - am(i,j)*Us(5,i1,j)&
         !                  +ap(i,j)*am(i,j)*( Us(3,i1,j)-Un(3,i,j) )&
         !                 )/( ap(i,j) - am(i,j) )
         !Gtm1 = ( ap(i-1,j)*Un(5,i-1,j) - am(i-1,j)*Us(5,i,j)&
         !                  +ap(i-1,j)*am(i-1,j)*( Us(3,i,j)-Un(3,i-1,j) )&
         !                 )/( ap(i-1,j) - am(i-1,j) )
         !hb_y = (Gt-Gtm1)/dy
         !hb_y = (Ud(1,i,j)*ccd(i,j)-Uu(1,i,j)*ccu(i,j))/dy
         !hb_y = 0.5_dp*( U(5,i+1,j)-U(5,i-1,j) )/dy
         hbavg_y(i) = hbavg_y(i) + hb_y*dz
      enddo
   enddo

   ! compute w and c
   do i = 1,n
      do j = 0,m
         i1 = i+1
         ! w calculation...................................
         do k = 1,j
            hv_y = (Gy(1,i,k)-Gy(1,i-1,k) )/dy
            !hv_y = ( Un(3,i,k) - Us(3,i,k) )/dy
            wwu(i,j) = wwu(i,j) &
                     -dz*( hv_y - hvavg_y(i)&
                     )/(0.5_dp*(Uu(1,i,j)+Ud(1,i+1,j)))
            !ww(i,j) = ww(i,j) - dz*(hv_y-hvavg_y(i))/U(1,i,j)
            !wwu(i,j) = wwu(i,j) &
            !         -dz*(0.5_dp/dy*( U(3,i+1,j)-U(3,i-1,j) ) - hvavg_y(i))&
            !         /(0.5_dp*(Un(1,i,j)+Us(1,i+1,j)))
         enddo
         wwd(i,j+1) = wwu(i,j)
      enddo
   enddo

   do i = 1,n
      do j = 1,m

         ! c calculation...................................
         !hb_y = 0.5_dp*( Us(5,i+1,j)+Un(5,i,j) &
         !               -Us(5,i,j)-Un(5,i-1,j) )/dy
         !hb_y  = Dm(1,i,j)
         !call minmod(theta*U(5,i,j)-U(5,i-1,j),&
         !            0.5_dp*(U(5,i+1,j)-U(5,i-1,j)),&
         !            theta*U(5,i+1,j)-U(5,i,j), hb_y)
         !hb_y = hb_y/dy
         !hb_y = ( Un(5,i,j) - Us(5,i,j) )/dy

         !Gt = ( ap(i,j)*Un(5,i,j) - am(i,j)*Us(5,i1,j)&
         !                  +ap(i,j)*am(i,j)*( Us(3,i1,j)-Un(3,i,j) )&
         !                 )/( ap(i,j) - am(i,j) )
         !Gtm1 = ( ap(i-1,j)*Un(5,i-1,j) - am(i-1,j)*Us(5,i,j)&
         !                  +ap(i-1,j)*am(i-1,j)*( Us(3,i,j)-Un(3,i-1,j) )&
         !                 )/( ap(i-1,j) - am(i-1,j) )
         !hb_y = (Gt-Gtm1)/dy
         !hb_y = (Ud(1,i,j)*ccd(i,j)-Uu(1,i,j)*ccu(i,j))/dy
         !hb_y = 0.5_dp*( U(5,i+1,j)-U(5,i-1,j) )/dy

         cc(i,j) = -0.5_dp*dz*( Un(5,i,1) - Us(5,i,1) )/dy/U(1,i,j)
         !cc(i,j) = -0.5_dp*dz*Dm(1,i,1)/U(1,i,j)
         !cc(i,j) = -0.25_dp*dz*( U(5,i+1,1) - U(5,i-1,1) )/dy/U(1,i,j)

         do k = 1,j-1
            hb_y = ( Un(5,i,k) - Us(5,i,k) )/dy
            hb_y1 = ( Un(5,i,k+1) - Us(5,i,k+1) )/dy
            !hb_y = Dm(1,i,k)
            !hb_y1 = Dm(1,i,k+1)
            !hb_y = 0.5_dp*( U(5,i+1,k) - U(5,i-1,k) )/dy
            !hb_y1 = 0.5_dp*( U(5,i+1,k+1) - U(5,i-1,k+1) )/dy
            !cc(i,j) = cc(i,j) - dz*(hb_y-hbavg_y(i))/U(1,i,j)
            !cc(i,j) = cc(i,j) - dz*(hb_y)/U(1,i,j)
            cc(i,j) = cc(i,j)-0.5_dp*dz*(hb_y+hb_y1)/U(1,i,j)
            !ccn(i,j) = ccn(i,j) - dz*(hb_y)/(0.5_dp*(Un(1,i,j)+Us(1,i+1,j)))
            !ccu(i,j) = ccu(i,j) - dz*(hb_y-hbavg_y(i))&
            !                        /(0.5_dp*(Un(1,i,j)+Us(1,i+1,j)))
         enddo
         !ccd(i,j+1) = ccu(i,j)
         !if ( dabs(ww(i,j)) < 1.d-15 ) ww(i,j) = 0._dp
         !if ( dabs(cc(i,j)) < 1.d-15 ) cc(i,j) = 0._dp 
      enddo
   enddo
   ! BCs
   wwu(:,0) = 0._dp
   !wwd(:,1) = 0._dp
   wwd(:,m+1) = 0._dp
   !wwu(:,m) = 0._dp

   !ccu(i,0) = 0._dp
   !ccd(:,1) = 0._dp
   !ccd(i,m+1) = 0._dp 
   !ccu(:,m) = 0._dp


   ! compute center values
   do i = 1,n
      do j = 1,m
         ww(i,j) = 0.5_dp*(wwu(i,j)+wwd(i,j))
         !cc(i,j) = 0.5_dp*(ccu(i,j)+ccd(i,j))
      enddo
   enddo
   call ghost_scalar(ww)
   call ghost_scalar(cc)


end subroutine wc_update2








