! Boundary Conditions File
! Rewrite if BCs are more complex

!==============================================================================

subroutine ghost(k, vec)                                                                       
   use common_data
   integer :: vi,k
   real(kind=dp),  dimension(k,0:n+1) :: vec 

   if (BCcase == 1) then ! zero extrapolation
      do vi = 1,k 
         vec(vi,0) = vec(vi,1)
         vec(vi,n+1) = vec(vi,n)
      enddo
   elseif (BCcase == 2) then ! periodic 
      do vi = 1,k 
         vec(vi,0) = vec(vi,n)
         vec(vi,n+1) = vec(vi,1)
      enddo
   endif
end subroutine ghost

!==============================================================================

subroutine ghost_ns_scalar(vecn, vecs)
   use common_data
   real(kind=dp),  dimension(0:n+1) :: vecn, vecs

   if (BCcase == 1) then ! zero extropolation
         vecn(0) = vecs(1)
         vecs(n+1) = vecn(n)
   elseif (BCcase == 2) then ! periodic
         vecn(0) = vecn(n)
         vecs(n+1) = vecs(1)
   endif
end subroutine ghost_ns_scalar

!==============================================================================

subroutine ghost_ns(k, vecn, vecs)
   use common_data
   integer :: vi, k
   real(kind=dp),  dimension(k,0:n+1) :: vecn, vecs

   if (BCcase == 1) then ! zero extropolation
      do vi = 1,k
         vecn(vi,0) = vecs(vi,1)
         vecs(vi,n+1) = vecn(vi,n)
      enddo
   elseif (BCcase == 2) then ! periodic
      do vi = 1,k
         vecn(vi,0) = vecn(vi,n)
         vecs(vi,n+1) = vecs(vi,1)
      enddo
   endif
end subroutine ghost_ns




