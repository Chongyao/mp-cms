# 1 "/usr/share/cmake/Modules/FortranCInterface/mymodule.f90"
# 1 "<built-in>"
# 1 "<command-line>"
# 1 "/usr/share/cmake/Modules/FortranCInterface/mymodule.f90"
module mymodule
  interface myinterface
     module procedure mysub
  end interface
contains
  subroutine mysub
  end subroutine mysub
end module mymodule
