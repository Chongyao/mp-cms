# 1 "/usr/share/cmake/Modules/FortranCInterface/call_sub.f"
# 1 "<built-in>"
# 1 "<command-line>"
# 1 "/usr/share/cmake/Modules/FortranCInterface/call_sub.f"
        subroutine call_sub
          !DIR$ NOINLINE
          call mysub()
          call my_sub()
        end
