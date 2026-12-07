import MachineRuntimeNetlist
import MachineRuntimeOutput

/-! Fixed runtime components. See FLAT_RUNTIME_PROOF_MAP_20261203.md for
input domain, cost conventions, dependencies, and verification status. -/

namespace Factoring.Aux.SProg
open Function TensorBoundaryBounds.BooleanNetlist

def runtimeCompiled : SProg := .seq runtimeNetlist (.seq (transfer 18 9 14) runtimeGather)

theorem runtimeCompiled_spec (s : Stacks) (p : CompiledWord)
    (hn : (s 15).length = p.gates.length) (hm : (s 17).length = p.outputs.length)
    (hs : s 14 = p.gates.flatMap (encodeGateBits (s 11).length))
    (ho : s 18 = p.outputs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length))
    (hg : ∀ g ∈ p.gates, g.left < 2^(s 11).length ∧ g.right < 2^(s 11).length)
    (hr : ∀ i ∈ p.outputs, i < 2^(s 11).length)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,8,9,12,16], s i = []) :
    runtimeCompiled.exec s = update (update (update (update (update (update s 15 []) 14 [])
      0 (eval p.gates (s 0))) 18 []) 17 []) 6 (runCompiled p (s 0)).value ∧
    runtimeCompiled.cost s ≤
      p.gates.length*((12*(s 11).length+24)*((s 0).length+p.gates.length)+
        8*(2*(s 11).length+2)*p.gates.length+42*(s 11).length+56)+
      p.outputs.length*((6*(s 11).length+12)*((s 0).length+p.gates.length)+
        8*(s 11).length*p.outputs.length+11*(s 11).length+18)+
      4*((s 11).length*p.outputs.length)+2*p.outputs.length+5 := by
  have incl : ([1,2,3,4,5,6,7,8,9,12] : List ℕ) ⊆ [1,2,3,4,5,6,7,8,9,12,16] := by decide
  obtain ⟨ne,nc⟩ := runtimeNetlist_spec s p.gates hn hs hg (fun i hi => hz i (incl hi))
  let t := update (update (update s 15 []) 14 []) 0 (eval p.gates (s 0))
  have hne : runtimeNetlist.exec s = t := ne
  have te := transfer_exec (src := 18) (tmp := 9) (dst := 14)
    (by decide) (by decide) (by decide) t (by simp [t,hz 9 (by simp)])
  have tc := transfer_cost (src := 18) (tmp := 9) (dst := 14)
    (by decide) (by decide) t (by simp [t,hz 9 (by simp)])
  let u := update (update t 18 []) 14 (s 18)
  have hte : (transfer 18 9 14).exec t = u := by simpa [t,u] using te
  have incl2 : ([1,2,3,4,5,6,7,8,9] : List ℕ) ⊆ [1,2,3,4,5,6,7,8,9,12,16] := by decide
  have hzu : ∀ i ∈ [1,2,3,4,5,6,7,8,9], u i = [] := by
    intro i hi
    have h0 : i ≠ 0 := by intro h; subst i; norm_num at hi
    have h14 : i ≠ 14 := by intro h; subst i; norm_num at hi
    have h15 : i ≠ 15 := by intro h; subst i; norm_num at hi
    have h18 : i ≠ 18 := by intro h; subst i; norm_num at hi
    simpa [u,t,update_of_ne h0,update_of_ne h14,update_of_ne h15,update_of_ne h18] using hz i (incl2 hi)
  obtain ⟨ge,gc⟩ := runtimeGather_spec u p.outputs (by simpa [u,t] using hm)
    (by simpa [u,t] using ho) (by simpa [u,t] using hr) hzu
    (by simp [u,t,hz 16 (by simp)])
  constructor
  · rw [runtimeCompiled,exec_seq,hne,exec_seq,hte,ge,runCompiled_value]
    dsimp only [u,t]
    funext j
    by_cases h14 : j = 14
    · subst j; simp
    by_cases h18 : j = 18
    · subst j; simp
    by_cases h17 : j = 17
    · subst j; simp
    by_cases h6 : j = 6
    · subst j; simp
    simp [update_of_ne h14,update_of_ne h18,update_of_ne h17,update_of_ne h6]
  · rw [runtimeCompiled,cost_seq,hne,cost_seq,hte,tc]
    have hlen : (s 18).length = (s 11).length*p.outputs.length := by rw [ho,encodedRefs_length]
    simp only [u,t,update_of_ne (show (11:ℕ) ≠ 14 by decide),
      update_of_ne (show (11:ℕ) ≠ 18 by decide),update_of_ne (show (11:ℕ) ≠ 0 by decide),
      update_of_ne (show (11:ℕ) ≠ 15 by decide),update_of_ne (show (0:ℕ) ≠ 14 by decide),
      update_of_ne (show (0:ℕ) ≠ 18 by decide),update_self,eval_length] at gc
    change runtimeGather.cost u ≤ _ at gc
    have ht18 : t 18 = s 18 := by simp [t]
    rw [ht18,hlen]
    omega

theorem runtimeCompiled_wf : runtimeCompiled.WF = true := by decide

theorem runtimeCompiled_stacks : runtimeCompiled.StacksBelow 19 = true := by decide

theorem runtimeCompiled_source (s : Stacks) (p : CompiledWord)
    (hn : (s 15).length = p.gates.length) (hm : (s 17).length = p.outputs.length)
    (hs : s 14 = p.gates.flatMap (encodeGateBits (s 11).length))
    (ho : s 18 = p.outputs.flatMap (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length))
    (hg : ∀ g ∈ p.gates, g.left < 2^(s 11).length ∧ g.right < 2^(s 11).length)
    (hr : ∀ i ∈ p.outputs, i < 2^(s 11).length)
    (hz : ∀ i ∈ [1,2,3,4,5,6,7,8,9,12,16], s i = []) :
    (runBinaryProgram ((s 11).map (fun _ => ()))
      (p.gates.map (encodeGateBits (s 11).length))
      (p.outputs.map (TensorBoundaryBounds.PrimeModularGates.encode (s 11).length)) (s 0)).value =
      some (runtimeCompiled.exec s 6) := by
  have hv := runBinaryProgram_value ((s 11).map (fun _ => ())) p (s 0)
    (by simpa only [List.length_map] using hg) (by simpa only [List.length_map] using hr)
  simp only [List.length_map] at hv
  rw [hv,(runtimeCompiled_spec s p hn hm hs ho hg hr hz).1,update_self]

end Factoring.Aux.SProg
