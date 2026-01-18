# 1 "/usr/share/cmake/Modules/FortranCInterface/call_mod.f90"
# 1 "<built-in>"
# 1 "<command-line>"
# 1 "/usr/share/cmake/Modules/FortranCInterface/call_mod.f90"
subroutine call_mod
  !DIR$ NOINLINE
  use mymodule
  use my_module
  call mysub()
  call my_sub()
end subroutine call_mod
