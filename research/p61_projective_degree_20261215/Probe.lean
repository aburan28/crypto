import Fibers
open Lean.Grind

#check Field.of_mul_eq_zero
#check Field.of_pow_eq_zero
#check FiberBound.productBound
#check FiberBound.sheets
#check FiberBound.totalDegree

example {i z t x : Nat} (hi : 16 ≤ 2*i+4) (hz : 6 ≤ z+4) (ht : 4 ≤ t+4)
    (d : x+i+z+t ≤ 32) : 2*x+16+2*6+2*4 ≤ 2*32+5*4 :=
  FiberBound.exterior hi hz ht d

example {x : Nat}
    (h : 2*x + 287455245334065600960^2 +
      2*17245283381799699868965476609842869638400 +
      2*14941329299480794196847329186702681760 ≤
      2*287455245334065600960*2025973262878574829120 +
      5*1430674605549708521694720) :
    x ≤ 523801157574885009535641136061160863411040 :=
  FiberBound.p61 h
