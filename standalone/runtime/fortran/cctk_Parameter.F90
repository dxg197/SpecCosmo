! Flesh Fortran module cctk_Parameter (interfaces to the parameter API).
module cctk_Parameter
  implicit none
  interface
     subroutine CCTK_ParameterSet (ierr, name, thorn, value)
       implicit none
       integer      ierr
       character(*) name
       character(*) thorn
       character(*) value
     end subroutine CCTK_ParameterSet
  end interface
end module cctk_Parameter
