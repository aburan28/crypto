import ECDLP.L96_Final

/-! Executable projections of the existing proof-bearing expression assembly.
The reductions erase unused semantic parameters; the expression syntax itself
is unchanged. These constructors do not yet carry a construction-time bound. -/
namespace ECDLP.L96
open Factoring.Aux

/-- Executable node-count syntax, extracted through existing owner definitions. -/
def gEreal2Code (r : Nat) : Ex :=
  dsimp% only [ECDLP.L96.gEreal2, ECDLP.L96.dummyPEx2,
    ECDLP.L96.realPEx2, ECDLP.L89.pexEdgeC, ECDLP.L89.clampPEx,
    ECDLP.L73.pexEdge, ECDLP.L96.gOf, ECDLP.L73.gEx,
    ECDLP.L73.offE, ECDLP.L73.blkLoop,
    ECDLP.L96.rInst2, ECDLP.L95.instEx2] (ECDLP.L96.gEreal2 r)

theorem gEreal2Code_eq (r : Nat) : gEreal2Code r = gEreal2 r := rfl

/-- Executable weight syntax from the existing weight-expression composition. -/
def btReal2Code (r : Nat) : Ex :=
  dsimp% only [ECDLP.L96.btReal2, ECDLP.L94.btEx,
    ECDLP.L94.srcBt, ECDLP.L94.occE,
    ECDLP.L73.decodeE, ECDLP.L73.offE, ECDLP.L73.blkLoop,
    ECDLP.L73.kcodeE, ECDLP.L73.djE, ECDLP.L73.dsE,
    ECDLP.L96.rInst2, ECDLP.L95.instEx2,
    ECDLP.L96.rPhi2, ECDLP.L83.phiExInst] (ECDLP.L96.btReal2 r)

theorem btReal2Code_eq (r : Nat) : btReal2Code r = btReal2 r := rfl

/-- Executable network syntax, preserving all five existing expressions. -/
def Ereal2Code (r : Nat) : NEx :=
  dsimp% only [ECDLP.L96.Ereal2, ECDLP.L96.dummyPEx2,
    ECDLP.L96.realPEx2, ECDLP.L96.Efields,
    ECDLP.L89.pexEdgeC, ECDLP.L89.clampPEx, ECDLP.L89.clampE,
    ECDLP.L73.pexEdge, ECDLP.L73.pex0,
    ECDLP.L64.szEx, ECDLP.L64.WEx, ECDLP.L64.cEx,
    ECDLP.L64.mMsg, ECDLP.L64.digE, ECDLP.L64.ppE,
    ECDLP.L64.nAE, ECDLP.L64.par2, ECDLP.L64.un1,
    ECDLP.L73.gEx, ECDLP.L73.nfEx, ECDLP.L73.nmEx,
    ECDLP.L73.wEx, ECDLP.L73.parEx,
    ECDLP.L73.decodeE, ECDLP.L73.offE, ECDLP.L73.blkLoop,
    ECDLP.L73.kcodeE, ECDLP.L73.djE, ECDLP.L73.dsE,
    ECDLP.L73.outEx, ECDLP.L73.outBody, ECDLP.L73.outChain,
    ECDLP.L73.wtEx, ECDLP.L73.wtChain,
    ECDLP.L73.carOutX, ECDLP.L73.carWX,
    ECDLP.L73.carJ, ECDLP.L73.carPC, ECDLP.L73.carPIB,
    ECDLP.L73.carOutL', ECDLP.L73.carWL', ECDLP.L73.carIn',
    ECDLP.L68.digE, ECDLP.L68.ppE, ECDLP.L68.nAE,
    ECDLP.L68.par2, ECDLP.L68.un1,
    ECDLP.L96.rInst2, ECDLP.L95.instEx2,
    ECDLP.L96.rPhi2, ECDLP.L83.phiExInst,
    ECDLP.L96.rKinds2, ECDLP.L95.kindsReal2',
    ECDLP.L90.kindsC', ECDLP.L90.midKindC',
    ECDLP.L79.guardKind, ECDLP.L79.faKindC, ECDLP.L79.ibKindC,
    ECDLP.L96.rSrc2, ECDLP.L81.srcWtSlot, ECDLP.L81.srcWt]
      (ECDLP.L96.Ereal2 r)

theorem Ereal2Code_eq (r : Nat) : Ereal2Code r = Ereal2 r := rfl

end ECDLP.L96
