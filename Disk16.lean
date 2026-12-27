/- Lean 4.0.0, core only. Scale by 10^18 and translate by (10^18,10^18).
   All determinants are in doubled-area units. The count is over triples of list
   positions. Positivity on every triple also excludes any repeated point. -/
import Init

namespace Disk16
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
abbrev Point := Nat × Nat
def scale : Nat := 1000000000000000000
def bound : Nat := 132269528621905129532202971703660441
def points : List Point :=
  [(2000000000000000000, 1000000000000000000),
   (1000000000000000000, 2000000000000000000),
   (0, 1000000000000000000),
   (1000000000000000000, 0),
   (1372423904731255173, 1092836243235916719),
   (907163756764083281, 1372423904731255173),
   (627576095268744827, 907163756764083281),
   (1092836243235916719, 627576095268744827),
   (1507631660245936778, 1844746796391740991),
   (155253203608259009, 1507631660245936778),
   (492368339754063222, 155253203608259009),
   (1844746796391740991, 492368339754063222),
   (1882993791869968425, 1469384664767709344),
   (530615335232290656, 1882993791869968425),
   (117006208130031575, 530615335232290656),
   (1469384664767709344, 117006208130031575)]

def dist (a b : Nat) := (a-b)+(b-a)
def sq (a : Nat) := a*a
def inside (p : Point) : Bool :=
  decide (sq (dist p.1 scale) + sq (dist p.2 scale) ≤ sq scale)
def twice (p q r : Point) : Nat :=
  dist (p.1*q.2 + q.1*r.2 + r.1*p.2) (p.2*q.1 + q.2*r.1 + r.2*p.1)

def firstTwo (p q : Point) : List Point → List Nat
  | [] => []
  | r :: rs => twice p q r :: firstTwo p q rs
def first (p : Point) : List Point → List Nat
  | [] => []
  | q :: qs => firstTwo p q qs ++ first p qs
def areas : List Point → List Nat
  | [] => []
  | p :: ps => first p ps ++ areas ps

theorem sizeAndDisk : points.length = 16 ∧ points.all inside = true := by decide
theorem cardinality : (areas points).length = 560 := by decide
theorem allTriples : (areas points).all (fun n => decide (bound ≤ n)) = true := by decide
theorem attained : (areas points).any (fun n => n == bound) = true := by decide
theorem decimalComparison : bound * 1000000000000000 > 2 * sq scale * 66134764310952 := by decide
#print axioms sizeAndDisk
#print axioms cardinality
#print axioms allTriples
#print axioms attained
#print axioms decimalComparison
end Disk16

