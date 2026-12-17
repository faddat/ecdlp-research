import Mathlib

namespace ConicTransfer

open scoped BigOperators

noncomputable section

abbrev Bit := Fin 2
abbrev BitMatrix (R : Type*) := Matrix Bit Bit R

variable {R : Type*} [CommSemiring R]

/-- Weight of a selected vertex, with state 1 denoting selection. -/
def vertexWeight (z : R) (i : Bit) : R :=
  if i = 1 then z else 1

/-- An edge contributes its weight when both endpoint states are selected. -/
def edgeWeight (w : R) (i j : Bit) : R :=
  if i = 1 ∧ j = 1 then w else 1

/-- Charge the next vertex and the edge from the current vertex. -/
def transfer (z w : R) : BitMatrix R :=
  fun i j => vertexWeight z j * edgeWeight w i j

theorem transfer_entries (z w : R) :
    transfer z w = !![1, z; 1, z * w] := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [transfer, vertexWeight, edgeWeight]

/-- For a fixed starting bit, sum over all subsequent bit choices.
The terminal weight is applied to the final bit. The starting bit is
uncharged here and can be weighted by the caller. -/
def continuation (z : R) (terminal : Bit → R) : List R → Bit → R
  | [], i => terminal i
  | w :: rest, i =>
      ∑ j : Bit, (vertexWeight z j * edgeWeight w i j) *
        continuation z terminal rest j

def transferProduct (z : R) (weights : List R) : BitMatrix R :=
  (weights.map (transfer z)).prod

@[simp] theorem transferProduct_nil (z : R) :
    transferProduct z [] = 1 := rfl

@[simp] theorem transferProduct_cons (z w : R) (weights : List R) :
    transferProduct z (w :: weights) = transfer z w * transferProduct z weights := rfl

theorem transferProduct_append (z : R) (left right : List R) :
    transferProduct z (left ++ right) =
      transferProduct z left * transferProduct z right := by
  simp [transferProduct, List.map_append, List.prod_append]

/-- The arbitrary terminal weight is propagated by the ordered product
of the edge matrices. This proves the transfer rule for every finite path. -/
theorem continuation_eq_transferProduct
    (z : R) (terminal : Bit → R) (weights : List R) (i : Bit) :
    continuation z terminal weights i =
      ∑ j : Bit, transferProduct z weights i j * terminal j := by
  induction weights generalizing i with
  | nil =>
      fin_cases i <;>
        simp [continuation, Matrix.one_apply]
  | cons w weights ih =>
      calc
        continuation z terminal (w :: weights) i =
            ∑ j : Bit, transfer z w i j *
              (∑ k : Bit, transferProduct z weights j k * terminal k) := by
          simp only [continuation, transfer, ih]
        _ = ∑ j : Bit, ∑ k : Bit,
            transfer z w i j * (transferProduct z weights j k * terminal k) := by
          simp only [Finset.mul_sum]
        _ = ∑ k : Bit, ∑ j : Bit,
            transfer z w i j * (transferProduct z weights j k * terminal k) := by
          rw [Finset.sum_comm]
        _ = ∑ k : Bit, (∑ j : Bit,
            transfer z w i j * transferProduct z weights j k) * terminal k := by
          simp only [Finset.sum_mul, mul_assoc]
        _ = ∑ k : Bit, transferProduct z (w :: weights) i k * terminal k := by
          simp only [transferProduct_cons, Matrix.mul_apply]

/-- A path has two free endpoints. The starting vertex is charged separately. -/
def pathPartition (z : R) (weights : List R) : R :=
  ∑ i : Bit, vertexWeight z i * continuation z (fun _ => 1) weights i

theorem pathPartition_eq_transfer (z : R) (weights : List R) :
    pathPartition z weights =
      ∑ i : Bit, ∑ j : Bit, vertexWeight z i * transferProduct z weights i j := by
  simp only [pathPartition, continuation_eq_transferProduct, mul_one, Finset.mul_sum]

/-- Close the path by identifying its final bit with the starting bit.
The closing step charges the starting vertex as its arrival vertex. -/
def cyclePartition (z : R) (weights : List R) : R :=
  ∑ i : Bit, continuation z (fun j => if i = j then 1 else 0) weights i

private theorem continuation_diagonal (z : R) (weights : List R) (i : Bit) :
    continuation z (fun j => if i = j then 1 else 0) weights i =
      transferProduct z weights i i := by
  rw [continuation_eq_transferProduct]
  fin_cases i <;> simp

theorem cyclePartition_eq_trace (z : R) (weights : List R) :
    cyclePartition z weights = (transferProduct z weights).trace := by
  simp only [cyclePartition, continuation_diagonal, Matrix.trace, Matrix.diag]

/-- Edge weights around an even alternating cycle. -/
def alternatingWeights (red blue : R) : Nat → List R
  | 0 => []
  | n + 1 => alternatingWeights red blue n ++ [red, blue]

theorem transferProduct_alternating (z red blue : R) (n : Nat) :
    transferProduct z (alternatingWeights red blue n) =
      (transfer z red * transfer z blue) ^ n := by
  induction n with
  | zero => simp [alternatingWeights]
  | succ n ih =>
      rw [alternatingWeights, transferProduct_append, ih, pow_succ]
      simp

theorem alternatingCycle_eq_trace (z red blue : R) (n : Nat) :
    cyclePartition z (alternatingWeights red blue n) =
      ((transfer z red * transfer z blue) ^ n).trace := by
  rw [cyclePartition_eq_trace, transferProduct_alternating]

theorem isolate_weight (z : R) : pathPartition z [] = 1 + z := by
  simp [pathPartition, continuation, vertexWeight, Fin.sum_univ_two]

/-- A shared edge contributes both colors, encoded by their product. -/
theorem shared_edge_weight (z red blue : R) :
    pathPartition z [red * blue] = 1 + 2 * z + z ^ 2 * red * blue := by
  simp [pathPartition, continuation, vertexWeight, edgeWeight, Fin.sum_univ_two]
  ring

end

end ConicTransfer
