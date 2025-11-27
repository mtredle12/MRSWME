subroutine ghost_scalar(vec)
   use common_data
   integer :: i, j, vdim, vi
   real(kind=dp) :: pp
   real(kind=dp), dimension(0:n+1) :: x
   real(kind=dp), dimension(0:n+1,0:m+1) :: vec 

   ! only used for ww, cc

   if (BCcase == 1) then 
      do i=1,n ! ww, cc are zero at top and bottom
         vec(i,0) = 0._dp
         vec(i,m+1) = 0._dp
      enddo
      do j = 1,m ! zero extrapolation
         vec(0,j) = vec(1,j)
         vec(n+1,j) = vec(n,j)
      enddo
   elseif (BCcase == 2) then
      do i=1,n ! ww, cc are zero at top and bottom
         vec(i,0) = 0._dp
         vec(i,m+1) = 0._dp
      enddo
      do j = 1,m ! periodic
         vec(0,j) = vec(n,j)
         vec(n+1,j) = vec(1,j)
      enddo
   endif

end subroutine ghost_scalar

!==============================================================================

subroutine ghost(vdim,vec)
   use common_data
   integer :: i, j, vdim, vi
   real(kind=dp) :: pp
   real(kind=dp), dimension(0:n+1) :: x
   real(kind=dp), dimension(vdim,0:n+1,0:m+1) :: vec 

   ! extra BC conditions used in flux_B_der_x and flux_B_der_y
   if (BCcase == 1) then ! zero extrapolation
      do vi = 1,vdim
         do i=1,n
            vec(vi,i,0) = vec(vi,i,1)
            vec(vi,i,m+1) = vec(vi,i,m)
         enddo
         do j = 1,m
            vec(vi,0,j) = vec(vi,1,j)
            vec(vi,n+1,j) = vec(vi,n,j)
         enddo
      enddo
   elseif (BCcase == 2) then ! periodic
      do vi = 1,vdim
         do i=1,n ! Neumann in z direction 
            vec(vi,i,0) = vec(vi,i,1)
            vec(vi,i,m+1) = vec(vi,i,m)
         enddo
         do j = 1,m
            vec(vi,0,j) = vec(vi,n,j)
            vec(vi,n+1,j) = vec(vi,1,j)
         enddo
      enddo
   endif
end subroutine ghost

!==============================================================================

subroutine ghost_ewns(vdim,vece,vecw,vecn,vecs)
   use common_data
   integer :: i, j, vdim, vi
   real(kind=dp) :: pp
   real(kind=dp), dimension(0:n+1) :: x
   real(kind=dp), dimension(vdim,0:n+1,0:m+1) :: vece, vecw, vecn, vecs

   ! extra BC conditions used in flux_B_der_x and flux_B_der_y
   if (BCcase == 1) then ! zero extrapolation
      do vi = 1,vdim
         do i = 1,n
            vecn(vi,i,0) = vecs(vi,i,1)
            vecs(vi,i,m+1) = vecn(vi,i,m)
         enddo
         do j = 1,m
            vece(vi,0,j) = vecw(vi,1,j)
            vecw(vi,n+1,j) = vece(vi,n,j)
         enddo
      enddo
   elseif (BCcase == 2) then ! periodic
      do vi = 1,vdim
         do i = 1,n ! Neumann in z direction
            vecn(vi,i,0) = vecs(vi,i,1)
            vecs(vi,i,m+1) = vecn(vi,i,m)

         enddo
         do j = 1,m
            vece(vi,0,j) = vece(vi,n,j)
            vecw(vi,n+1,j) = vecw(vi,1,j)

         enddo
      enddo
   endif
end subroutine ghost_ewns

!==============================================================================

subroutine ghost_nsud_scalar(vecn,vecs,vecu,vecd)
   use common_data
   integer :: i, j
   real(kind=dp), dimension(0:n+1,0:m+1) :: vecu, vecd, vecn, vecs

   ! Only used for ww, cc

   if (BCcase == 1) then 
      do i = 1,n ! ww, cc = 0 at top and bottom
         vecu(i,0) = 0._dp
         vecd(i,m+1) = 0._dp
      enddo
      do j = 1,m ! zero extrapolation 
         vecn(0,j) = vecs(1,j)
         vecs(n+1,j) = vecn(n,j)
      enddo
   elseif (BCcase == 2) then ! periodic
      do i = 1,n ! ww, cc = 0 at top and bottom
         vecu(i,0) = 0._dp
         vecd(i,m+1) = 0._dp
      enddo
      do j = 1,m ! periodic
         vecn(0,j) = vecn(n,j)
         vecs(n+1,j) = vecs(1,j)
      enddo
   endif

end subroutine ghost_nsud_scalar

!==============================================================================
















