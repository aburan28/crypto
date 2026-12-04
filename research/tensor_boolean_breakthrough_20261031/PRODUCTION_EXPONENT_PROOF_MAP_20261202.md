# Complete the production schedule evaluator before claiming schedule cost

Source review: GrowingArityDiagonalSchedule.ProductionExplicitExponent r L =
16*(edgeFamily r).Zu L+127. L60_Exp3.Zu = zT+zC+zP at ellOf L.
Current checked setupChainCaller computes zC ONLY. UniformPrefixSchedule searches stages0..n and length window0..10n using this full exponent; outer search/construction costs are excluded by its current theorem.

Existing components to reuse:
- setup_width_prefix_spec computes scale/level/K/G/K³/width from actual input0.
- setup_chain_caller_spec computes actual zC with all setup costs.
- ECDLPExponentPolynomialCost.ePolyE, eval_ePolyE_family, ePolyE_bdd/cost_polynomial already handle F.ePoly; DO NOT rederive.
- eval_log2E_lett/log2E_lett_bdd and checked log cost for the remaining polynomial-size arguments.
- edge_chain_uniform_parameters and edge_chain_mbn_uniform supply numeric bounds.
- T1 r=max(T0of r)(4*Uc r^4), T0of=18(r+1)^2+3(r+1)+1; existing concrete_threshold_uniform_bound supplies polynomial value bound. This threshold is not a new exponential obstacle.

Next missing arithmetic:
L65_Arith.eOf(U,Wm,S,K,g)=S+(U/g+Wm)+(U/g+Wm)*(2*g/K)+ltopOf(U,Wm,K,g)*K.
Generic expression over U/Wm/S/K/g and a computed top-width component can reuse the known width value. A six-component numeric Bdd contract atR should yield an8*(R+1)^2 envelope (P<=2R,D<=2R,P*D<=4R²,LT*K<=R²,total<=3R+5R²). This is DESIGN ONLY, no new Lean draft yet. State generically in Ex owner, apply existing arithmetic Bdd constructors; actual eOf refinement needs LT equal to original ltopOf. Build immediately for the zT consumer.
Actual zT=F.eFam+F.ePoly at computedmbn; reuse ePolyE and original edge U/W/S/node formulas.
Actual zP =
ell*Gm4*(log2(Wn+1)+1)+(log2(mbn)+1)+(log2(L+ell+64)+1)
+40*(log2 K+1)+(3*K^8+50)*(log2(K+2)+1).
Its five logarithm arguments have existing polynomial numeric envelopes for r<=n,L<=10n. Reuse checked log laws; no assumed cost bound.

Assembly scope:
1. Structure Ex/Bdd/eval/cost and existing Cmd compiler, not new syntax.
2. Existing laws named above; first missing generic law is six-component eOf arithmetic envelope.
3. Actual NetFamily.zT,zP and ProductionExplicitExponent, no replacement model.
4. Typecheck generic arithmetic probe then actual family instance, then combined production exponent.
5. Only missing components; preserve mbn sharing explicitly or charge recomputation.
6. Inheritance/fidelity: old source identities plus generic arithmetic/log laws; exact runtime registers specified before writing code.

Important hazards:
- zCE's lexical mbn binding does not leave mbn in scalar13; comp_spec preserves other low registers. Reusing mbn requires an explicit shared lexical binding or another charged computation.
- Current setupChainCaller overwrites0 with zC. Preserve input length explicitly before other summands, or assemble them in one expression; do not read overwritten0 as n.
- Program family is indexed by n (syntax depth/budget). Completing this evaluator still does not price constructor/serialization or supply one input-independent machine.
- Existing Cmd/Ex sizeOf resource theorems explicitly do NOT count construction time.
- Existing wrapFn exports an output ARRAY, whereas this caller's result is scalar0. Arrays are preserved by the current caller, so a wrapper alone must not be advertised as serializing zC. Use the actual compiler-state theorem or add a charged scalar-to-output encoding if needed.
- Existing prefix_driver_simulation_canonical already gives a scheduled family's bit-stack cost/output under its curve hypotheses; it explicitly excludes schedule evaluation and program construction. Do not duplicate it or promote its scope.
- Full collector, round-cost certification and recovery remain separate even after a full production-exponent evaluator.

Generic first consumer now specified: Ex.eFamFromWidthE(u,w,s,k,g,l) is exactly four additions/products around the original P=u/g+w and D=2g/k, using a computed ltop component l. No new AST or machine. Three laws in EFamArithmeticProbe: exact evaluator (sole opening of the expression), generic Bdd8(R+1)^2 from six BddR inputs, and an instance refinement to ECDLP.L65.eOf under eval(l)=ltopOf(...). First generic-law consumer is the actual zT top arithmetic; no cost conclusion is assumed. Assembly table: existing .add/.mul/.div/.lit; inheritance SB.B_add/B_mul/B_div, UCost.Bdd_mono, eval_le_of_Bdd, Nat.div_le_self. Default axioms/limits only. Probe remains unchecked until the serial gate finishes. Actual edge parameters and complete zT/zP combination follow only after this law checks.

Actual family assembly prepared in EFamEdgeFragment.lean: edgeU and edgeW inherited from L72, setting size composed from lit Scn and XpE3, K/G/top width from registers5/6/12. eval_edgeEFamFromWidth rewrites the generic evaluator and existing eval_edgeU/eval_edgeW/eval_XpE laws, then the original family definitions agree definitionally. Hypotheses exactly name the scale and loaded width. This is an evaluation identity only; actual numeric envelopes and cost remain subsequent obligations. Fragment must be concatenated after the generic probe and checked after its success; it is not yet checked.

Next gate: shared scaled-power intermediate bound. Structure Ex/Bdd; use SB.B_pow2/B_mul/B_lit/B_var and eval_pow2. Generic law over coefficient a, exponent c>=1, scalar register i and pow2 workspace t; assumptions c<=a, 2<=R, a*(2^sigma i)^c<=R. From positivity obtain a<=R and power<=R; sigma i<=2^sigma i<=(2^sigma i)^c, so c*sigma i<=a*power<=R. This bounds every existing pow2 component. No new expression/algorithm. First consumers: actual edgeU, edgeW, and Scn*XpE3. Owner Ex, upstream candidate; place in a shared low-dependency module upon integration so WidthCost can reuse it instead of duplicating its local powB argument. Then eFam numeric envelope is an instance of eFamFromWidthE_bdd using those three bounds and B_var for5/6/12. Fidelity: numeric envelope still requires numeric component output bounds; later uniform theorem must discharge them fromr<=n,L<=10n and exact loaded registers. Prepare scratch only during frozen audit; no result claimed before Lean success.

Uniform consumer: use edge_chain_uniform_parameters unchanged to bound K,G, and K^2*Ltop by its polynomial W; K>=48 yields Ltop<=W. Let C=2000000*(n+1), X=40*n+4, J=3*(48+10*n)^8, W=10000000*(n+1)*X*(1+J)+20*n*J^4, R=C*X+J+W+2. Xs_X4_le and Xs_pos bound each actual U/W/S component by C*X. Then apply edgeEFamFromWidth_bdd_numeric at the exact loaded5/6/11/12 values. Existing cost_le_of_Bdd and a syntactic depth<=100 law yield a fixed polynomial source-cost envelope. This prices the expression after setup, not construction or the whole schedule. Opening edgeEFamFromWidth and pow2 for the single depth lemma is needed because no generic bound for this new composite exists; semantic proof remains by the evaluator law. Three declarations: uniform instance obligation, syntactic depth law, cost endpoint. No changed source formula or extra asymptotic hypothesis.

zP source review (08:24 UTC): its final coefficient3*Kb^8+50 equals Gs+50 by existing Gs_eq. Reuse loadedG6 rather than computeK^8 again. Gm4 is definitionally G*G*(G*G), so compose existing multiplications. topSet outputs5..9=K,G,K^3,2G+1,K^G; it does NOT loadG^4. The source Wn is F.c*F.X(n)^4+F.c*(G*F.X(n)^3)+2*ell*Gm4. It is not Ltop and not the optimized widthK^2*Ltop; substituting those would change zP. Actual edge Wn requires cE r=10000000*(r+1), distinct from Uc/Wcn. Existing edge_chain_uniform_parameters already bounds this preciseWn. mbn must be explicitly computed/shared using existing mbnE, not read from stale13 after zCE.

Next semantic component gate: Ex.zPFromComponentsE takes seven existing expression components ell,g4,w,mb,n,k,g and composes the exact five source terms; each log is .lett0(argument)log2E, using existing eval_log2E_lett/log2E_lett_bdd. The bound-variable update is scoped only inside each log and does not overwrite n in the caller. Generic evaluator is a law in Ex; source zP refinement is an instance obligation under seven exact component equalities. This refinement does not establish those equalities or any cost; concrete assembly and bounds must follow. Source Gs_eq justifies replacing3K^8 by suppliedG. New assembly is add/mul/lit/lett and existinglog2E only. First consumer is originalNetFamily.zP; no new syntax or replacement model. One evaluator lemma opens the composite, all later work uses it.

zP Bdd assembly: seven components bounded byR. PutH=2R+65 so all five log arguments+1<=H. Existing log2E_lett_bdd then bounds their internal computations atV=8192(R+1)^3, since2H<=V. Log-plus-one outputs<=H byNat.log_le_self. The five terms are bounded byR²H,H,H,40H,(R+50)H; total=(R²+R+92)H<=V. Build generic Ex.zPFromComponentsE_bdd over those seven Bdd contracts; firstconsumer actualzP. Inheritance: Bdd_mono, B_add/B_mul/B_lit, log2E_lett_bdd, eval_log2E_lett, Nat.mul_le_mul. No logarithm treated asfree. This is a generic intermediate-value law, not concrete cost until actual componentcontracts and expressiondepth are established.

Integration order after successful probes: new ECDLPScaledPowerCost imports FactoringAux.EngineMulBdd and owns generic scaled_pow2_bdd; ECDLPWidthCost imports it and replaces its local powB/edgeU/edgeW construction with two applications, preserving its theorem statement. ECDLPFamilyArithmeticCost can import ECDLPWidthCost directly instead of SetupChainCaller; append actual numeric and uniform cost laws. ECDLPZPArithmeticCost should import ECDLPExponentPolynomialCost (plus explicit original L60_Exp3 if necessary), own generic zP syntax/evaluation/Bdd and NetFamily refinement. Register both new modules, build WidthCost/FamilyArithmeticCost/ZPArithmeticCost together once, then review source/fidelity and remaining real-component zP contracts. Do not execute integration while frozen audit or any probe is running.

Next actual zP input bound must include J^4 separately from W: ell=0 annihilates the2ellGm4 term, so W alone need not bound the computed Gm4. Use existing edge_chain_mbn_uniform bound20n+40nJ^4(W+1)+9. Proposed commonR at leastW+J^4+mbbound+10n+64. Runtime inputmap0=n,5=K,6=G,11=scale,12=width,307=ell. Explicit sharedmbn binding13 before body; adapt existingePolyE with scoped1/2/3/4 bindings andactualnodes828(r+1)XpE2. No code drafted for this assembly yet.

Concrete zP input gate: existing Ex and NetFamily.Wn/zP. Generic fourthPowerE(g)=g*g*(g*g) matches Gm4; evaluator is sole opening, Bdd law uses B_mul and square<=fourth power viaNat.le_self_pow. edgeWnFromSetupE computes cE*XpE4 + G*(cE*XpE3) + (2ell)*G4. The middle product reassociates source cE*(G*XpE3) to reuse the scaled-power block; exact evaluator proves equality byring and subsequent cost must charge this expression. edgeZPFromSetupE plugs ell307,G4,Wn,mbn13,n0,K5,G6 into existing zPFromComponentsE. Family identities require exact loaded values; mbn13 must later be discharged with an explicit sharedmbnE binding. Generic laws belong in Ex; Wn/zP refinements are instance obligations. No cost claim until concrete Bdd contracts are proved. Scratch probe must run after frozen audit, one Lean at a time.

Wn numeric instance sketch: from exact evaluated sum U+G*S+(2ell)*G^4<=R andG>=1, obtain each nonnegative summand<=R. U=cE*X^4 givescE<=R and2<=R; X>=1 givesS=cE*X^3<=U. G^4<=R givesG<=R; positivityG^4 gives2ell<=its summand<=R. Apply scaled_pow2_bdd toU/S, fourthPowerE_bdd toG4, andB_mul/B_add for the remaining original arithmetic. This discharges intermediates from an output bound plusG4, not from an assumed runtime. Firstconsumer actualzP commonR; exact source identity plus existinguniformWn/Gbounds will discharge the numeric premises. New declaration is an instance obligation inL72, no newmodel.

Actual zP uniform endpoint gate: existing edge_chain_uniform_parameters and edge_chain_mbn_uniform provide level<=10n,G<=J,Wn<=W,mbn<=M=20n+40nJ^4(W+1)+9 forr<=n,L<=10n. TakeR=W+J^4+M+10n+64. K<=G<=J<=J^4<=R; G^4<=J^4<=R. Exactloadedregisters0/5/6/11/13/307 instantiate Wn numeric and fourth-power laws, then generic zPFromComponentsE_bdd yieldsBdd8192(R+1)^3. Single syntactic depth lemma opens actual zP composite, log2E and pow2 to establishdepth<=100; existingcost_le_of_Bdd then givesfixedpolynomial sourcecost. Three declarations: concrete uniform instance, depth law, cost endpoint. The mbn13 premise remains explicit and must be removed by the following sharedmbnE binding; no claim yet for full setup/caller or whole exponent.

Shared mbn gate: edgeZPSharedE(r,l)=.lett13(mbnE48 l 0 12 13)(edgeZPFromSetupE r). Existing NetFamily.eval_mbnE_family and eval_lett discharge the mbn13 value premise under the loaded width; Function.update_of_ne preserves0/5/6/11/307. Uniform cost uses edge_mbnE_cost_uniform + concrete edgeZPFromSetupE_cost_uniform in the updated environment. IMPORTANT correction: actual Ex.cost(.lett) is componentcost+bodycost+12, as already used inedge_zCE_cost_uniform; no separate value-copy overhead in this source model. Bit-copy simulation remains separate. BoundU+12M+100n+110+Pz, withU fromexistingmbnE theorem andPz fromactualzP endpoint. Two instance endpoints, no new primitive or cost assumption; no preloadedmbn premise survives. Loaded setup parameters and indexed syntax construction remain explicit separate obligations.

ePoly adapter gate: use existing NetFamily.eval_ePolyE_family and ePolyE_bdd, do not rederive polynomial/log formula. Actual nodes expression828(r+1)*XpE2 reads scale11 and is definitionallynodesE aftereval_XpE. Scoped bindings1=K5,2=G6,3=mbn13,4=computednodes adapt the existing evaluator's0..4 layout; input0 staysn. Two semantic instance laws: actualnodes and adapter; evaluator assembly uses foureval_lett rewrites and existingfamily theorem in the updatedstate. This is semantics only untilnode Bdd andbound preservationunderbindings are proved. mbn13 stillexplicitshared-inputpremise, laterdischarged by fulloutermbn binding. No newpolynomial formula or algorithm. Prepareprobeonly, queued aftercurrentsharedzPprobe.

ePoly numeric adapter cost gate: use existingePolyE_bdd over updated0..4 state. Scalar0/5/6/13<=R and actualnodevalue828(r+1)*(2^sigma11)^2<=R suffice. Sharedscaled_pow2_bdd provesnodeintermediates; positivityofnodevalue givesR>=2. Four B_lett applications preserve0 andload1/2/3/4; bodycontract is existingePolyE_bdd, not newarithmetic. Liftinputbounds to512(R+1)^2 with Bdd_mono. A singledepthlemma<=100 pluscost_le_of_Bdd givespolynomialsourcecostincludingallfourbindings. Threeinstance/depth/endpointlaws; exactactualparameteruniformboundswillbe suppliedwhencombiningfullbody. No runtimepremise or changed ePoly formula.

Complete exponent assembly gate: Structure Ex with eval/cost, existing ProductionExplicitExponent=16*(zT+zC+zP)+127. Compose eFamFromWidth and ePoly adapter by add, chainMaxE with checked budget by add, actual zP by add, then mul16/add127. Shared outer lett13 computes mbnE once. Existing component evaluator laws and eval_lett are the only semantic dependencies; exact width and setup premises remain explicit. Instance body endpoint first, then shared endpoint. Inheritance: eFam by eval_edgeEFamFromWidth; ePoly by eval_edgeEPolyFromSetupE; chain by edge_chainMaxE_budget_eval; zP by eval_edgeZPFromSetupE; mbn by eval_mbnE_family; arithmetic by eval. No new algorithm, no changed source. Sole opening of the new composite is this evaluator lemma; original exponent closes definitionally. Cost must charge add right-values and mul operands per Ex.cost, not merely sum component costs. Full setup and uniform cost follow separately; no solver or breakthrough claim.

Full body cost identity: unfold only new edgeExponentBodyE and Ex.cost constructors, retaining component cost/eval opaque. Three inner additions charge2p+2c+2z+36; multiplication by16 charges38*(f+p+c+z)+9; final addition127 charges267. Hence total component costs+2p+2c+2z+38*(f+p+c+z)+312. This exact model identity is a law of the new composite, not an asymptotic bound. Ring closes arithmetic; later endpoint replaces component costs and values by existing uniform bounds.

Setup interface extension gate: existing setup_width_prefix_spec proof already establishes5=K,6=G,11=sOfn before final width loader, and get6 preserves them. Rename its single proof to setup_width_prefix_full_spec, append these exact equalities after its cost conclusion. Preserve original setup_width_prefix_spec statement by projection from the strengthened theorem, avoiding rederivation and keeping all callers compatible. New full evaluator consumer uses extra equalities to remove preloaded parameters. No command change, no runtime-bound change; inheritance get6/h55/h56/h511. Probe strengthened theorem and compatibility projection before integrating.

Compiler connection gate: existing VB/comp_spec and mbnE_vb/chainMaxE_vb own compilation. Show complete expression VB t for913<=t and14+3d<=t by those two laws and structural VB reduction of fixed arithmetic components (sole opening for register resource contract). Instantiate t=max913(14+3d). Existing complete evaluator plus comp_spec yields exact output and sourcecost upper bound, with source cost still explicit until uniform theorem. Setup-state evaluator endpoint applies setup_width_prefix_full_spec and eval_edgeExponentSharedE; no new command semantics. These are resource instance and semantic endpoints; neither claims a polynomial bound from syntax size.

Complete command assembly: setupExponentCaller=seq setupWidthPrefix (comp sharedExponent output0 t), t=max913(14+3ellOfn). Existing compiler contract preserves arrays and bounds commandcost by sourcecost; run_seq_of_results adds1. Exact result isProductionExplicitExponent, cost bound remains pre.cost+sourcecost+1, explicitly not yet uniform. This sole run composition uses no new machine/primitive.

ePoly uniform endpoint gate: choose J and M from existing chain parameter and mbn bounds, N=828*(n+1)*(40*n+4), R=J+M+10*n+N. Existing Xs_X4_le and Xs_pos bound X² by40n+4; coefficient monotonicityr<=n bounds nodes byN. K<=G<=J; inputL<=10n; mb<=M. Instantiate checked numeric ePoly Bdd theorem, then cost_le_of_Bdd/depth100. Two instance/endpoint declarations; no new runtime assumption and no changed ePoly formula. Separate N avoids rederiving Wn arithmetic merely to absorb a smaller term.

Total-cost missing value gate: full arithmetic cost needs chainMax value, not only its cost. Use existing generic chainMax_le as stated. Its W0 input may be chosen W: weighted sum23^d*a+24^d*b<=24^d*(a+b)<=24^d*W follows from existing weighted budget and23<=24. Bound its level clause by division<=numerator, log<=argument, N+2G4<=W. Bound base clause likewise. Thus Y=14W+7+(G4+9)*(W+mb+2G+65)+W+2*(mb+K0+65). Generic law over original chainMax in Factoring.Aux, not re-prove chain recursion. First consumer actual edge chain value needed by fullbody cost. No new chain algorithm, no runtime premise. Assembly probe must compile before instance endpoint.

Full body uniform endpoint: instantiate existing f/p/z Bdd and cost bounds, use eval_le_of_Bdd for values; instantiate chainMax_value_polynomial with W,J,actualmb, then monotonicitymb<=M givesVc. Existing edge_chainMaxE_cost_uniform givesCc. Rewrite sole exact bodycost law and combine inequalities to Cf+Cp+Cc+Cz+40(Vf+Vp+Vc+Vz)+312. This is loose fixed polynomial in outer budgetn; no changed assumptions and not asymptotic attacktime. The factor40 safely dominates the38/40 arithmetic coefficients.

Shared full exponent uniform cost: same body envelopes in state tau=update sigma13 actualmb; Function.update_of_ne preserves setup registers. eval_mbnE_family gives computedmb; edge_mbnE_cost_uniform givesU+12M+100n+98. Exact let cost adds12. Apply fullbodycost bound in tau, sum to U+12M+100n+110+bodybound. Instance endpoint, no new primitive/assumedruntime. Setup composition follows via existing setup_exponent_caller_spec and strengthened prefix bounds.

Setup uniform endpoint: actual prefix state suppliesallloadedfields toshareduniformcost (L=n); prefixfullspec supplies original P+Q+T+Ww+5; setup_exponent_caller_spec composes with+1. Sum exactlyP+Q+T+Ww+6+sharedbound, preserving outputandarrays. No newrun proof or changes to commands. This is polynomial source/commandcost only; constructionandbit simulation remain separate.

Correction after source search: ECDLPTopLoaderCost.topSet_scheduled_cost ALREADY proves subexponential actual topSet cost along ellOfn using original uni_exp/lvlV envelope. Do not optimize loader merely to demand polynomial where subexponential suffices. Extract its numeric-envelope argument into topSet_scheduled_envelope with same quantifiers k>=1,existsC,foralln,5*((64*(lvlV(Kb48ellOfn)+1)^3)^5+2)+1<=C*2^(n/k). Preserve existing topSet_scheduled_cost as endpoint from topSet_spec+envelope. Existing proof is moved, not rederived; fullsetupcost theorem can consume numericT envelope directly. Inheritance uni_exp'shV/hZ, pow_absorb, topSet_spec. No program change. Prior last-turn gap was polynomial only, not absence of scheduledsubexponential theorem.

Polynomial absorption gate: structure Polynomial Nat (Mathlib), not a new syntax. Missing generic numeric bridge p.evaln<=p.eval1*(n+1)^p.natDegree follows from eval_eq_sum_range and Finset.sum_le_sum, each exponenti<=natDegree. Apply existingECDLP.L80.poly_subexp as stated to getforallk>=1 existsC foralln p.evaln<=C2^(n/k). Generic law inPolynomial namespace/upstreamcandidate. Full arithmetic envelope will be one Polynomial Nat composed from existingnumericformulas; eval laws identify it without expanding coefficients. No computationalfeasibility claim about constructing gigantic coefficients; polynomial onlyproof-levelcostbound.

Polynomial representation gate: setupExponentPolynomial is the existing full cost envelope with loaderT removed, allother terms composed in Polynomial Nat using X for inputlength. PB is explicitly its definition(64*(4V²+1)^3)^100. A single eval identity (eval_add/mul/pow/natCast/X) identifies this proof-level polynomial with the existingnumericbound. It neither changesmachine nor runtime model. Fullcommand estimate<=poly.evaln+T; combine nat_eval_subexponential and topSet_scheduled_envelope with samek, addcoefficients. Statement quantifies allr<=n/allstatesinputn and preserves exactoutput/arrays. Source construction/bitcost and collector remain excluded.

Eval-identity proof repair: keep original single polynomial definition and theorem statement, introduce local numeric and polynomial intermediate names, prove each local eval equality using only current constructor laws and prior equalities. No twenty new theorem/definition wrappers. Final change matches same component assembly and rewrites their eval laws; do not recursively expand all polynomial lets. This implements the existing proof sketch with shared intermediate results, unchanged hypotheses/limits.

Further repair evidence: local intermediate evalequalities now close; remaining recursion is definal equality checking the single flat nested-let polynomial at finalchange. Represent its existingnumericcomponents as named proof-level Polynomial Nat definitions in SetupExponentPolynomialData, in source dependencyorder. Each is one existing costcomponent, not a new algorithm/structure/certificate. Keep one evaluator theorem with local proof steps; no repeated top-level proof family. Explicit noncomputable applies only Mathlib polynomial bound object, not setup/evaluator command.

Alternative after repeated eval-definitional recursion: bypass Polynomial representation entirely for fullconsumer. Existing AlongScheduleSubexponential already has multiplication closure and PrimeHowellBitCost.alongScheduleSubexponential_add. Add generic constant/input/power closure in same predicate's owner scope using existing Polynomial.nat_eval_subexponential for Cc/X and multiplication induction for fixed exponent. Then compose numericbound functions directly. This is not a new predicate or algorithm; avoids gigantic polynomial definitional equality. Oldpolynomialprobes remain rejected scratch only. First consumer fullsetup numericenvelope.


## Follow-on compiler and syntax resources

The frozen exponent batch passed the full audit at 833c1f9126ec70620947aedd4338dbca74831c51 (2347 declarations, 36 named additions, eight equations, zero removals). The following resource batch is subsequent work and has standalone checks only until its own full audit.

Post-audit scalar wrapper gate: existing Copied.PLib.wrapDec/run_wrapDec transfers source scalar0 into machine memory0 (not integer bitstring serialization). Generic steps_wrapDec_le and sq_bound yield(preK+costK+7)*(len+kmax+srcCost+1)^2; layOf(s,0), Cmd.nvars/narrs/kmax_le_sizeOf give coefficient12*sizeOfs+135 andlen+S+srcCost+1. Generic wrapper cost law ownerPLib, no specialized reproving. Concrete setup exponent raw-memory endpoint follows run_wrapDec and setup_exponent_caller_spec atSt.initxs; indexedsyntaxfamily, no fixed universalconstructor or serializedoutput claim. Prepare scratchprobe only while frozenaudit runs; queue one Lean aftergate finishes. Source theorem setupwholecost alreadychecked; numericprogramsize and construction/bitserialization remain open.

Next resource gate (scratch whileauditfrozen): existing Ex.comp_sizeOf_le alreadyboundscompileroutput, do not reprovecompiler. Missing sourceinput size is recursivechainMaxE/mlE. Two one-step bounds expose only one constructor layer, retain eLevE/LnE/recursivechild as opaque components. chain step adds<=20b+100; mlEstep adds<=2Gs^4+10vL+10b+100. OwnerFactoring.Aux/Ex, genericK0,d,registers,logarithm. Lateruniformboundsmustboundcomponentliteralparameters anditerate recurrence; neither newlawpricesconstruction. Firstconsumer completecaller size bridge applies existingcomp_sizeOf_le andCmd.seq.sizeOf_spec, retainingactualexpressionsize/prefixsize. No newalgorithm or machine model. Queueafter scalarwrapper; do notreportuntilEXIT0.

Fixed level syntax gate: existing LP, eBrE/ePolyLE/eLevE/LnE expression constructors. NumericR bounds literalparametersK,G, registers vl/vM and logarithm syntaxsize. Existing naturalpower monotonicity boundsK³,G³,G⁴ andG*G³ by(R+1)^4. Component size endpoints Ln/eBr/ePoly<=1000(R+1)^4 andeLev<=3000(R+1)^4 byexistingconstructor size laws, keepingLn/ePoly opaqueineLevconsumer. One opening percomponent forsyntax size; theseare resource laws, neverconstructiontime. Recursivesize step firstconsumer, thenruntimewrapper cost. Draft onlyuntilserialcheck.

Recursive syntax assembly gate: chainMaxE_size_polynomial overcommonR boundsalllevelK/G, currentvl/vM, scratchb+3d, logsize. Existingpending eBr/eLev/Ln resource laws andone-stepchainlaw give(d+1)*5000(R+1)^4 by structuralinduction, no recurrence semantic reproof. mlE analogousscratchb+2d and(d+1)*2000(R+1)^4. Childbudget follows b+3+3d=b+3(d+1) or b+2+2d; componentliteralGs^4 boundedby(R+1)^4. Firstconcreteconsumer uniformKb/GsbyexistingKb_mono/Gs_mono withK0=48 anddepth<=ellOfL. Theseare syntaxresources, notconstructorcost. Preparefragmentandqueueafterlevelsyntaxpass.

Uniform syntax endpoint gate: logarithmbudget expression size<=2budget+50000 bysingleconstructoropening. ForL<=10n letJ=3(48+10n)^8,R=J+30n+2*(380+66(n+1))+50014. Existingedge_chain_uniform_parameters atarity0 supplieslevel/Gbounds; Kb_mono/Gs_mono andK_le_G boundeveryj<=ellOfL byJ<=R. R coversregisters12/13, scratch14+3ell (also13+2ell), andactualbudgetlogsize. Applypendinggenericchain/ml syntaxbounds thenell<=10n toobtain(10n+1)*5000(R+1)^4/(10n+1)*2000(R+1)^4. No assumptionofconstructorcost; exactsameexpressions. Genericlogsyntaxlawupstreamcandidate,uniformboundsinstanceendpoints. Queueafterrecursiveproof.

All five probes now pass with standard axioms. The recursive base case uses Nat.one_le_pow after positivity failed; no statement or limit changed. Generic syntax laws remain upstream candidates in Factoring.Aux; concrete scheduled laws instantiate them. Numeric syntax size does not price construction. Scalar output is raw memory, not serialized bits.


## Complete expression size assembly

 existing Ex syntax, sizeOf constructor laws; fixed eFam/ePoly/zP components each <=100000000(r+1)+10sizeOf(log2E)+10000 by their single defining constructor expansion, leaving log2E opaque. This is linear in r plus a fixed syntax constant. mbnE size <=mlE size+vN+100. Combine existing edge_chainMaxE_size_uniform and edge_mlE_size_uniform; exact shared/body constructor layers add <=200. Owner generic mbn law Ex; fixed component instances L72; uniform assembly TensorBoundaryBounds. Reuses recursive bounds as stated, no new recurrence or runtime assumption. First consumer full compiled caller resource bound, not constructor runtime.

Six laws passed standalone with standard axioms. The final bound is (10n+1)*7000*(R+1)^4+300000000*(n+1)+30*sizeOf(log2E)+30400, with the existing polynomial R from the recursive syntax bound. The fixed log2E syntax size is independent of input. This bounds the expression only; setup-prefix and construction costs remain separate.


## Setup and complete compiled size

 only edgeL0v r syntax varies with r; cset sE/ellE/kbE307, copy31643 and topSet43 are fixed commands. Leave their sizes opaque as a fixed additive constant. Bound edgeL0v by10000000(r+1)+10000 using single syntax expansion; apply existing comp_sizeOf_le atd12,t1000, then Cmd.seq.sizeOf_spec foractualprefix. No expansion offixedloaders and no inferenceaboutconstructorcost. Finally instantiate existing setupExponentCaller_size_le with full expression bound and ellOfn<=n.

Three laws passed standalone. The final compiled size bound is C+1000W(1001+9W)+1000E(914+3n+9E)+1, with fixed C, linear W and previously checked polynomial E. Automation on the large fixed constant exceeded elaboration recursion; explicit Nat addition/product monotonicity closes the same bound without increased limits. This counts syntax resources only.


## Compiled scalar wrapper execution rate

 existing AlongScheduleSubexponential with const/input/add/mul/pow closure. Numeric size envelope uses existing polynomial components W,J,R,E and fixed setup syntax constant; introduce named numeric components only for sharing (same bound, no algorithm change). Explicit closure terms prove rate, then existing setupExponentCaller_size_uniform supplies pointwise size. Wrapper consumer combines this rate and setup_exponent_caller_subexponential at3k with existing steps_wrapDec_le_size; square plus coefficient gives exponent3, using existing mul_div_mul_le. Output correctness inherited setup_exponent_wrapDec_value. Indexed command family only, no construction/serialization claim.

Both laws passed standalone with standard axioms. The size rate composes existing add/product/power closures. Execution applies size/input/source rates at3k, then the existing square wrapper bound and mul_div_mul_le. The output is the exact ProductionExplicitExponent in raw memory0; no bitstring encoding or constructor cost is claimed.


## Scalar wrapper bit-simulation cost

 fullP_spec computes outOf(final memory), whose length is memory0 and bits test memory(i+1)nonzero. For wrapDec memory0 is exponent; therefore this is NOT binary encoding of exponent. Prove cost only for this literal fullP wrapper, no outputserialization claim. Missing generic lits_wrapDec bound <=20+6S+(S+2)S uses existing lits_pro_le/lits_compile_le/Cmdresources and max; fullP cost then applies existing theorem atsize/step/input rate5k, resource quadraticE² times timecubeE³, absorbE^5 via mul_div_mul_le. No simulator reproof or altered model.

Both laws passed standalone with standard axioms. The bit cost applies fullP_spec without changing its output convention. This is explicitly a cost-only endpoint and does not encode the exponent in binary.


## Resource batch validation and fidelity

The six resource modules contain 28 named laws. Each passed standalone checking with standard axioms; the final focused build passed 9,751 jobs. The frozen full-project audit at 78503e2f3039f4e475567138ac5074eb7d0fb487 passed 2,378 declarations with zero trusted exceptions: 28 named laws and 3 generated equations added to the previous 2,347, with no removals. All 17 archived logs passed SHA-256 round-trip verification. The preceding frozen exponent batch passed 2,347 declarations with no removals.

| Claim | Endpoint | Scope and inheritance |
| --- | --- | --- |
| Full command syntax has a polynomial bound | setupExponentCaller_size_uniform | Original numeric syntax; comp_sizeOf_le plus fixed prefix and recursive expression bounds; no constructor runtime |
| Scalar wrapper returns the exact exponent with subexponential steps | setup_exponent_wrapDec_subexponential | Indexed command family, raw memory0; run_wrapDec and steps_wrapDec_le_size |
| Literal fullP wrapper has subexponential bit-stack cost | setup_exponent_fullP_cost_subexponential | fullP_spec cost projection only; output is outOf of memory, not binary exponent encoding |

Generic syntax and compiler laws are upstream candidates in their existing Factoring.Aux/Ex/PLib namespaces. Study endpoints instantiate those laws and existing schedule bounds. No new machine model, custom axiom or raised proof limit is introduced. The prior source setup and exponent evaluator are unchanged.


## Concrete interval coverage and encoding components

Structure above: Nat powers/minimum, Finset interval/image, ZMod representatives, the existing scalar compiler and ECDLP.L80 bit commands. Coverage is the existing A=0 canonical-dilation theorem over prime fields; other curves are not covered by this endpoint.

Theorems used as stated: minimalIntegralRoot_eq, pow_nthRoot_le, lt_pow_nthRoot_add_one, Finset.card_image_iff, ZMod.val_natCast_of_lt, canonical_threshold_power_bound_of_scale, zmodCanonical_oneTwelfth_machine_coverage_and_draws, outLen_le, bitsC_run and oneA_run. The earlier draft root-envelope and eventual-prefix statements duplicated existing laws and were discarded before execution.

Objects and assembly: B=nthRoot(r+1)(p-1)+1, T=image(cast)(Icc 1 B). Existing adjacent-power inequalities identify B with the collector's least covering root. Positive-interval cardinality and representatives follow by injectivity of the cast below p. Positive admissible arity bounds the production exponent below field size; this supplies interval/arity/field bounds. The coverage endpoint applies the original theorem to these premises and retains all its curve, characteristic and nonsingularity hypotheses.

| Operation | Inheritance | Kind and owner |
| --- | --- | --- |
| Root specification | Mathlib nthRoot inequalities | Generic Nat law |
| Collector root identity | minimalIntegralRoot_eq | Instance endpoint |
| Interval cardinality/values | card_image_iff, card_Icc, val_natCast_of_lt | Generic ZMod law |
| Numerical coverage conditions | Existing exponent lower bound and power/interval laws | Study instance obligations |
| Coverage and draw allowance | zmodCanonical_oneTwelfth_machine_coverage_and_draws | Study endpoint |
| Exponent value rate | outLen_le plus checked scalar wrapper bound | Study endpoint |
| Output representation | bitsW_eq_ofFn, testBit_numCells, valL_bitsW | Generic PLib laws |
| Initialized bit command | seq(oneA 60)(bitsC dst source), existing execution laws | Generic L80 composition |

The 13 named laws passed standalone checks with standard axioms. The focused integrated build passed 9,752 jobs. The frozen full-project audit at 03b9b74cdc540c11e273d6c1b2a5b5bdabf7847b passed 2,394 declarations with zero trusted exceptions: 13 named laws and 3 generated equations added to the previous 2,378, with no removals. All 13 archived logs passed SHA-256 round-trip verification. The prior resource audit passed 2378 declarations at 78503e2f3039f4e475567138ac5074eb7d0fb487. Root construction time, schedule evaluation, complete collector/recovery execution and expected runtime are excluded. Initialized bits use a preloaded width and do not set the output-array length; fixed-width output representation is not a canonical integer serializer. No full ECDLP claim.

The combined coverage proof initially needed its power base made explicit (2^10 rather than an inferred base for 1024); the statement and proof limits were unchanged. Generic Nat/ZMod/PLib/L80 laws are upstream candidates in those owning namespaces.

## Checked array label parser and selected-position refinement

 generic upstream candidate over Factoring.Aux.iterF and Trial.valFrom, then Ex expression instance. Existing laws: valFrom_append_single, List.range_succ, Ex.eval_bitRd; compiler execution will inherit Ex.comp_spec later. Missing law is iteration over mapped range = Horner fold; no matching source law found. Sketch: successor iterF -> induction hypothesis -> valFrom_append_single. Open iterF once in that generic bridge because no fold characterization exists. Expression joins iter, add, mul, bitRd; width and offset are scalar registers, x/y distinct loop binders. Its semantics inherit eval constructors and bitRd; only loop-body register substitution is new. Inheritance: list step range_succ/map_append; Horner step valFrom_append_single; arrays eval_bitRd; machine compilation pending comp_spec; cost pending. Both laws generic upstream candidates, no curve hypotheses. Fidelity: numeric forward scan only, not framing/sign/collector or runtime proof. Probe first, integration/audit later.

Compiled forward scan endpoint: apply Ex.comp_spec to the existing forwardBits expression, discharge VB by constructor laws, rewrite value using eval_forwardBits. Preserves arrays and low nonoutput registers via Wr. Cost remains Ex.cost, not yet a numerical/asymptotic bound. No new compiler proof.

Forward scan cost step: reuse valL_lt and valFrom_reverse for all prefix-state bounds; no accepted-coordinate assumption. Generic iterF bound inherits prior range bridge. Open source cost once in generic forwardBits cost law; existing cost_le_of_Bdd requires more intermediate certificates and gives a weaker bound. Exact body accounting yields <=10*s+2*j+48, plus5 loop charge; sum_le_sum and sum_const yield 16+width*(10*2^width+2*width+53). This is the existing unary source/compiled cost model, not a new bit-stack bound. Offset influences address but source rd cost is defined constant after index evaluation. Owner upstream Factoring.Aux.Ex. Compiler endpoint inherits prior Wr and transitivity. All arrays arbitrary, rejected coordinate values included.

Collector-width cost endpoint: use existing ECDLP.L102.pow_size_le as stated (2^sizeB<=2B+1, includes B=0), replacing only exponent in compiled_forwardBits_cost. Result16+sizeB*(20B+2sizeB+63); no new size theorem. Next format simplification: whole point chunk is x bits followed by sign, so its big-endian value is canonicalLabelNat; use valFrom_append_single and endian bridge, rather than independent sign extraction algorithm. This semantic format law alone does not certify strict framing or coordinate rejection.

Strict sized-label parser gate: generic Ex composition checkedSizedValue k len limit v e = ifEq(var k)(var len)(lett v e (ifLt(var v)(var limit)(add(var v)1)0))0. Owner Factoring.Aux.Ex, upstream candidate; parameters e and scalar registers. Existing ifEq/eval_ifEq provides length guard, lett evaluates e once, ifLt range guard; success label+1, failure0. Required limit!=v so binding preserves limit. Missing generic evaluation/cost law for this composition; opening once justified no existing combined law found. Cost chain: <=16 equality tests +12 let +24 range/success = cost(e)+52, regardless rejection. Compiler endpoint uses comp_spec+VB, then forwardBits laws. Input length is supplied scalar metadata; relation to actual stored array length/transcript still required, cannot claim end-to-end framing. Fidelity: checked scalar-length and numeric limit contract, no collector or bit-stack result.

Arbitrary-block decoder gate: existing decodeCanonicalLabel_append_sign handles nonempty blocks; List.reverseRecOn exhausts all lists, and malformed length reduces via decodePointChunk. Missing format law is mapFin.val decoder = length-guard then whole-label range-check. Owner MachineLabelBridge, quantified all B,width,bits. No cost claim from this law. Then array/list refinement assumes actual len scalar=bits.length and each in-range cell nonzero iff corresponding Bool; ext_getElem/map_range gives exact scanned list only on accepted length. Compile via compiled_checkedForwardBits and rewrite output; cost unchanged. Source content representation is a hypothesis, not runtime normalization or unpriced conversion.


Integration inventory: MachineLabelParserCost 19 laws; ECDLPArrayDecoderCost 4; MachineCollectorSelection 2. All standalone checks and focused integrated build (9,695 jobs) passed; The frozen full-project audit at aeed5c46c8347c72998c755fc7ed72f7372e066e passed 2,423 declarations with zero trusted exceptions: 25 named laws and 4 generated equations added to the previous 2,394, with no removals. All 17 archived logs passed SHA-256 round-trip verification. Array/list representation and scalar metadata are explicit hypotheses, not implementations. Selector runtime remains unbounded. Generic laws in Factoring.Aux/ECDLP namespaces are upstream candidates; compiler execution inherits Ex.comp_spec; list semantics inherit valFrom_reverse/append_single; size envelope inherits L102.pow_size_le; arbitrary-array decoder inherits eval_cost_normA and bdd_valE. No field-specific algebra is reproved.

## Whole-witness parser integration (2026-12-02; full audit passed)

The new command reads the actual input length, requires n blocks of k bits,
parses each block, writes encoded labels into a distinct output array, then scans
for rejection. At k=width+1 and limit=2B it agrees with decodeMachineLabels.
Accepted labels are stored as value+1; zero is rejection. This is parser
correctness and source-machine cost, not relation discovery or solver correctness.

Instance gate: structure Ex/Cmd/St/Wr and existing list decoders. Existing laws
comp_spec, run_seq/run_ifZero, loop_inv/loop_cost_le, checkedForwardBits decoder,
and List take/drop provide the assembly. Missing components were only metadata,
indexed blocks, output invariant, scan, guard and representation bridges. They
were checked standalone before integration; no fresh compiler or curve proof.
Dependency order: generic command laws and block contracts, then representation
endpoints. Generic laws are upstream candidates for Factoring.Aux and the shared
decoder library. No new limits or trusted tactics. Toolchain remains Lean 4.35.0
with unchanged lake-manifest.json dependency pins.

| Claims / declarations | Kind, owner, count | Contracts and inheritance | Verification |
| --- | --- | --- | --- |
| cost_arrayLabelParser, eval_arrayLabelParser_decoder, compiled_arrayLabelParser_decoder | Generic law and instances, MachineLabelMetadata, 3 | Actual cell0 length, array representation, distinct scalar binders; checkedSizedValue/forwardBits/comp_spec | Standalone passed; focused build passed |
| decodeCanonicalLabel_some_length; decodeMachineLabels_some_lengths/some_block/of_blocks/iff_blocks/exists_iff | Generic decoder laws, MachineWitnessBlocks, 6 | Exact arity*(width+1) length and indexed blocks; recursive decoder, List.ofFn | Standalone passed; focused build passed |
| indexedLabel; Wr.seq_write; write loop; allLabelsValid; checkedLabelArray; input-length guard; guardedLabelArray laws | Generic machine laws, MachineWitnessParserCost, 21 | Compiler frame, loop invariants, sequential costs, distinct input/output arrays for semantic composition | Standalone passed; focused build passed |
| indexedLabel_decoder, guardedLabelArray_decoder, guardedLabelArray_decoded_output | Representation instances/endpoints, MachineWitnessParserRefinement, 3 | scalar0=width+1, scalar2=2B, scalar3=arity, actual cell0=bits.length, nonzero input cells encode bits, distinct arrays | Standalone passed; focused build passed |

For k=initial scalar0 and n=initial scalar3, guarded command cost is at most
`n*(105+k*(10*2^k+2*k+59+4*n)+1)+65+31*n+2*k*(2*n+6)`.
This charges the length-check multiplication and includes rejected inputs.
Accepted output has cell0=n and cell(i+1)=labels[i].val+1 for i<n. All nonoutput
arrays are preserved. No promise is made for cells beyond n or rejected output.
Zero arity, B=0 and malformed lengths are covered without additional assumptions.

Assembly and inheritance: Ex.ifEq compares stored length with n*k; Cmd.seq joins
its compilation, Cmd.ifZero rejection, the write loop and compiled positivity
scan. Wr supplies low-register/array preservation; the loop supplies metadata and
prefix cells. Refinement uses List.getElem_take/drop and the existing block
parser theorem, then decoder block contracts. Definitions are opened only at
composition boundaries to apply those laws. Classical.choose appears solely in
the semantic existence proof, never in the machine; no conversion is executed.

Fidelity: the 33 unique named laws establish this parser's contracts under the
stated representation, not the collector's runtime or bit-stack complexity.
Finite selected-position search runtime, relation-machine complexity, complete
overhead, solver correctness and seed-independent runtime remain open. No
measured speedup or subexponential ECDLP theorem is claimed. Frozen full-project proof gate, declaration delta and archive receipts passed as recorded below.

Focused build receipt: `lake build MachineLabelMetadata MachineWitnessBlocks MachineWitnessParserCost MachineWitnessParserRefinement` passed 9,675 jobs, EXIT0 (witness-integrated-build.log/status). Full frozen audit passed as recorded below.

The frozen full-project audit at 29941e191783c171358d39b2b034ae1e3f5daf54 passed 2,463 declarations with zero trusted exceptions: 33 named laws and 7 generated declarations added to the previous 2,423, with no removals. All 15 archived logs passed SHA-256 round-trip verification.

## Tagged-answer and accepted-position integration (full audit passed)

Structure: existing Factoring.Aux Ex/Cmd/St/Wr and ECDLP.L116 collector predicates.
Source-first assembly: canonical none=[false], some=true::witness.bits; payload copying, tag checking, strict witness parsing, and scanning precomputed acceptance flags are separately charged.
Existing laws: comp_spec, Cmd.loop_inv/loop_cost_le', nColl_take, nColl_pos, posAlg_acc, Nat.count_succ/count_strict_mono, and prior guardedLabelArray contracts.
Missing generic components were first checked in standalone probes; integrated generic commands remain upstream candidates for crypto-lean. Collector endpoints are instances over explicit array/history representation.
Dependency order: tagged command cost -> tagged semantic refinement; flag count and shared prefix-representation law -> accepted positions. Factor-base cost specializes the prior parser bound.
Shared count_flags_eq_nColl_take replaces the three repeated predicate/count conversions; endpoints inherit the existing nColl/posAlg laws without redoing nth proofs.
Inheritance: array/scalar frames from command contracts; count increments from Nat.count_succ; unique position writes from count_strict_mono; canonical decoding from guardedLabelArray_decoder; final positions from existing posAlg_acc/nColl_pos.
Fidelity: canonical encoded answers only, not malformed-input tri-state classification. Flag production, relation-oracle runtime, and bit-complexity costs are excluded. Source scan bound 11*N+9 includes initialization and count header. No full ECDLP runtime claim.
Verification: standalone predecessors and integrated build passed; full axiom audit passed as recorded below. No limit increases or new axioms.

- MachineTaggedAnswerCost: `run_payloadCopyStep`, `payloadCopyLoop_cost`, `payloadCopyLoop_output`, `copyTaggedPayload_cost`, `copyTaggedPayload_output`, `eval_successfulAnswerTag`, `cost_successfulAnswerTag`, `compiled_successfulAnswerTag`, `taggedLabelArray_flag`, `taggedLabelArray_cost`, `taggedLabelArray_success_state`.

- MachineTaggedAnswerRefinement: `machineAnswerDecoder_some_isSome`, `guardedLabelArray_machineAnswer_decoder`, `taggedLabelArray_cons_decoder`, `taggedLabelArray_machineAnswer_decoder`, `copyTaggedPayload_cons_representation`, `taggedLabelArray_decoded_output`.

- MachineWitnessFactorBaseCost: `guardedLabelArray_factorBase_cost`.

- MachineAcceptedFlagCount: `iterF_count_positive`, `eval_positiveFlagCount`, `cost_positiveFlagCount`, `compiled_positiveFlagCount`, `count_flags_eq_nColl_take`, `eval_positiveFlagCount_nColl`, `compiled_positiveFlagCount_nColl`.

- MachineAcceptedPositions: `run_acceptedPositionStep`, `acceptedPositionLoop_cost`, `acceptedPositionLoop_output`, `acceptedPositionLoop_posAlg`, `acceptedPositions_cost`, `acceptedPositions_output`, `acceptedPositions_nColl`, `acceptedPositions_posAlg`.

The frozen full-project audit at 40cbf95f443b353bdaf58ea6baa1d13baf56177b passed 2,503 declarations with zero trusted exceptions: 33 named laws and 7 generated declarations added to the previous 2,463, with no removals. All 15 archived logs passed SHA-256 round-trip verification.

## Represented-history pipeline integration (full audit passed)

Structure: existing PLib.Cmd/St, Ex.Wr, Nat.count and the canonical machine-answer decoder. Existing laws used as stated: run_copySeg, run_addTo, run_sc_frame, Cmd.loop_inv, loop_cost_sum, taggedLabelArray_machineAnswer_decoder and acceptedPositions_output/cost. No new interpreter, counting induction or copy-loop proof. Generic frame/composition laws are upstream candidates for crypto-lean.

Object and source format: one source array has record count at cell0, then length-prefixed canonical tagged answers. The represented offsets start at1 and satisfy offset(j+1)=offset(j)+encodedLength(j)+1. Actual execution reads lengths and advances the cursor; offsets are proof-side representation witnesses, not free computed machine data. Literal parser configuration0/2/3 is explicit. Mutable input/payload/output/flags arrays have the stated separation conditions; semantic position results also require flags!=positions. The caller supplies k>=4 and parser.nvars<=k; outer index/bound arek+7/k+8.

Dependency order and inheritance: generic scalar footprint -> library record loader/cursor -> parser frames -> record parser/flag writer -> loop invariant and summed cost -> actual header initialization -> selected-position scan. Each layer's standalone assembly probe passed under default limits with standard axioms. Exact array updates preserve prior flags and offset recurrences; count predicate transport uses Nat.count_mono_left or filter_congr.

Results at their formal strength: historyPositions reads an already represented history, parses each record, and writes the accepted-record count and one-based selected indices in order. Its cost is the sum of the per-record parsing/loading bounds plus11*N+19, including metadata and the scan. The per-record summand is sc3*(105+sc0*(10*2^sc0+2*sc0+59+4*sc3)+1)+98+31*sc3+2*sc0*(2*sc3+6)+4*(len-1)+14*(len+1)+31. This is source-machine cost; producing the oracle history, a concrete List encoding/producer refinement, bit simulation of this composite, charged program construction and the complete expected-time solver remain separate. Existing scheduled oracle/driver bounds are not negated by these remaining composition obligations.

Verification: 28 named standalone laws passed. Focused integrated build passed (9686 jobs); frozen full audit passed as recorded below. No sorry/native_decide/custom axioms or raised limits are introduced.

- MachineCommandFrame: `Factoring.Aux.Copied.PLib.Cmd.mem_wsc_lt_nvars`, `Factoring.Aux.Copied.PLib.Cmd.run_sc_frame_of_nvars_le`.

- MachineTaggedParserFrame: `Factoring.Aux.Ex.labelArrayLoop_config`, `Factoring.Aux.Ex.checkedLabelArray_config`, `Factoring.Aux.Ex.guardedLabelArray_frame`, `Factoring.Aux.Ex.taggedLabelArray_frame`.

- MachineHistoryRecordLoader: `Factoring.Aux.Copied.PLib.loadRecord_cost`, `Factoring.Aux.Copied.PLib.loadRecord_output`, `Factoring.Aux.Copied.PLib.nextRecord_cost`, `Factoring.Aux.Copied.PLib.nextRecord_output`, `Factoring.Aux.Copied.PLib.nextRecord_high_frame`.

- MachineHistoryRecordParser: `Factoring.Aux.Copied.PLib.parseRecord_cost`, `Factoring.Aux.Copied.PLib.parseRecord_cursor`, `TensorBoundaryBounds.parseRecord_machineAnswer_decoder`, `Factoring.Aux.Copied.PLib.parseRecord_frame`, `Factoring.Aux.Copied.PLib.run_flagRecord`, `Factoring.Aux.Copied.PLib.flagRecord_cost`, `Factoring.Aux.Copied.PLib.flagRecord_frame`, `TensorBoundaryBounds.flagRecord_machineAnswer_decoder`.

- MachineHistoryFlagLoop: `TensorBoundaryBounds.historyFlagLoop_output`, `Factoring.Aux.Copied.PLib.historyFlagLoop_cost`, `Factoring.Aux.Copied.PLib.historyFlagLoop_high_frame`, `Factoring.Aux.Copied.PLib.historyFlags_run`, `TensorBoundaryBounds.historyFlags_output`, `Factoring.Aux.Copied.PLib.historyFlags_cost`.

- MachineHistoryPositions: `TensorBoundaryBounds.historyPositions_count`, `TensorBoundaryBounds.historyPositions_selected`, `Factoring.Aux.Copied.PLib.historyPositions_cost`.

The frozen full-project audit at 23214c1aaaaedf641bccf7e621d37f9c0765bf95 passed 2,537 declarations with zero trusted exceptions: 28 named laws and 6 generated declarations added to the previous 2,503, with no removals. All 17 archived logs passed SHA-256 round-trip verification.

## Initialized scheduled history record integration (full audit passed)

Structure above: PLib.Cmd/St, L61.Keep/Orc and L77.ZSpecAt, with existing machine-answer encodings. Theorems used as stated: run_copySeg, run_addTo, Cmd.run_sc_frame/run_ar_frame, L77.driver_out_from, strings_len', nlen_le, len_encB_ge, lexLeast_some_mem_strings, prefix_guarded_oracle_canonical/keep and driver_bound_rate_transfer. Generic frame, copy and driver laws are upstream candidates for crypto-lean.

Object as instance: prepareDriver followed by the existing drvZ with the actual scheduled wrapped oracle, then appendRecord. Driver input array0 is already startingMemory(encB x). The history array is distinct from output array2 and above driver.narrs; cursor registerk+2 is at least9 and above driver.nvars. Stored nonzero natural cells retain their existing Boolean interpretation; no normalization command or free conversion is assumed.

Assembly probe and missing components: PrefixHistoryRecordRateProbe.lean checked all15 named laws with standard axioms and default limits. The missing primitives were array-footprint preservation, copying an output record to a history cursor, cursor advancement and driver metadata setup. Driver execution reuses the arbitrary-state owner theorem through singleton ZSpecAt; no new driver induction or asymptotic argument.

Inheritance: copy/header/cells/old-history prefix from run_copySeg; advancement from run_addTo; cursor and history preservation from generic frames; actual output from driver_out_from and existing parsedLexLeast encoding equality; output length from string membership; schedule oracle from prefix_guarded_oracle_canonical; final rate from driver_bound_rate_transfer. Input representation and footprint premises remain explicit obligations of the outer producer.

Source and proof fidelity: store cost12*(L+1)+21; append cost14*(L+1)+27; metadata setup costs11 including terminalskip1. Initialized driver plus append costs at most drvBound+14*(encoded-answer-length+1)+40. Encoded-answer length is at most m*(encoded-input-length+1)+1, so the combined cost is at most twice drvBound. The final endpoint retains all canonical coordinates, Gx, empty initial prefix and sufficiently-large-field threshold; for every q>=1 it bounds this single-record source execution by C*2^(fieldbits/q). It does not charge constructing the input array, evaluating the schedule or building the program, the outer history loop, bit simulation of this composite, Howell/recovery or complete expected-time solver execution. These remain open; this endpoint is not a complete solver or measured speedup.

Controlled openings: storeRecord and prepareDriver use existing primitive exact-run laws; the numeric overhead comparison alone opens drvBound. Command aliases caused recursive elaboration/kernel conversion in the initial scheduled probe; direct contract application fixed it without raising limits. A draft metadata cost10 omitted terminalskip; the checked cost11 corrects that sketch without changing the machine model.

Verification: standalone15-law probe passed. Focused integrated build passed 9714 jobs; frozen full audit passed as recorded below. No sorry, native_decide, custom axioms or added proof limits.

- MachineArrayFrame: `Factoring.Aux.Copied.PLib.Cmd.mem_war_lt_narrs`, `Factoring.Aux.Copied.PLib.Cmd.run_ar_frame_of_narrs_le`.

- ECDLPDriverFromState: `ECDLP.L61.driver_out_pointwise_from`.

- MachineHistoryRecordStore: `Factoring.Aux.Copied.PLib.storeRecord_cost`, `Factoring.Aux.Copied.PLib.storeRecord_output`, `Factoring.Aux.Copied.PLib.appendRecord_cost`, `Factoring.Aux.Copied.PLib.appendRecord_output`.

- MachineHistoryRecordProducer: `TensorBoundaryBounds.appendRecord_machineAnswer`, `TensorBoundaryBounds.driver_append_history`, `Factoring.Aux.Copied.PLib.prepareDriver_run`, `TensorBoundaryBounds.initialized_driver_append_history`.

- ECDLPDriverOutputLength: `ECDLP.L61.encOut_lexLeast_length_le`, `ECDLP.L61.driver_append_bound_le_twice`.

- PrefixHistoryRecord: `TensorBoundaryBounds.prefix_initialized_history_record`, `TensorBoundaryBounds.prefix_initialized_history_record_subexponential`.

The frozen full-project audit at 7cc52096642f6860cfe16563823de53569d04038 passed 2,555 declarations with zero trusted exceptions: 15 named laws and 3 generated declarations added to the previous 2,537, with no removals. All 9 archived logs passed SHA-256 round-trip verification.

## Charged staged-driver history producer integration (full audit passed)

Structure above: PLib.Cmd/St, L61.Keep/Orc, existing encB/parsedLexLeast encodings, and Nat-valued record offsets. Theorems used as stated: run_fillSeg, run_cleanStr/cleanArr_zero, existing driver and append contracts, generic command frames, Cmd.loop_inv, loop_cost_sum, and Mathlib monotoneOn_of_le_add_one. Objects: clear/reload, stagedRecord, and produceHistory are compositions of existing commands. No replacement machine semantics or new driver/loop induction.

Assembly probes: ProducerHeaderOutputProbe.lean checked all 25 named laws at default limits with standard axioms. Eight owner modules follow the bottom-up dependency graph below; generic memory/frame/offset laws are upstream candidates. Missing components addressed only when consumed: clear dirty input tails; semantic driver input preservation; stored input-code refinement; protected cursors; staged driver record; producer loop output and cost; charged initialization and history-count write. Source and earlier six-field sketches are preserved in /workspace/scratch/production-exponent-assembly-plan.md.

Inheritance table:

| Operation | Existing contract |
| --- | --- |
| Clear occupied input and reload canonical memory | run_fillSeg, run_cleanStr, cleanArr_zero |
| Preserve driver input and external state | Keep.ar, run_ar_frame/run_sc_frame, boundCmd_run, loop_inv |
| Load input record and advance cursor | nextRecord_output/cost/high_frame |
| Execute oracle driver and append answer | initialized_driver_append_history and driver_out_from |
| Preserve prior record cells | record-offset recurrence, monotoneOn_of_le_add_one, append prefix frame |
| Iterate actual producer and charge its cost | Cmd.loop_inv and loop_cost_sum |
| Initialize cursors/count and write history header | primitive run laws and producer-loop high-register frame |

Formal fidelity: produceHistory_output reads an already represented flat input stream, runs the fixed-arity driver under Keep and pointwise Orc contracts, writes every parsedLexLeast answer record and the actual input count, and preserves source/zero-tail state. The array and register separation premises, initial zero-tail and canonical input-stream representation are explicit. This is an implemented producer with a conditional oracle contract, not a uniform complete ECDLP solver. The scheduled oracle has separate existing contracts; its instantiation and batch rate remain later composition work.

Costs: reload is 6*(oldLength+1)+11*newLength+33. A staged producer body is bounded by 14*(inputLength+1)+6*(oldLength+1)+11*inputLength+62+drvBound+14*(answerLength+1)+40. The loop adds one per iteration and one final step. Four initializers and the final count write add ten, yielding the sum of body bounds plus per-iteration overhead plus eleven. The previous input length is a proof annotation inherited from actual canonical memory. No encoding or parameter computation is silently inserted.

Still open: constructing the input stream from curve computations, uniform schedule/program construction, scheduled batch rate, bit simulation of this composite, collector/Howell/recovery composition and seed-independent complete expected time. No measured speedup or complete subexponential solver claim.

Controlled openings: clear/reload/store composites use named component run laws; roundBody/innerBody/bitCmd open once for their missing semantic array frame because Keep can preserve an array that is syntactically written. Driver opens once to compose these frames. stagedRecord and produceHistory open only at component joins. No new sorry, native_decide, custom axiom, maxHeartbeats or maxRecDepth. Failed elaboration attempts are retained; final scratch checks passed. Focused integration build and frozen full audit passed as recorded below.

- MachineInputReload: `Factoring.Aux.Copied.PLib.clearStringArray_cost`, `Factoring.Aux.Copied.PLib.clearStringArray_output`, `Factoring.Aux.Copied.PLib.reloadStringArray_cost`, `Factoring.Aux.Copied.PLib.reloadStringArray_output`.

- MachineSemanticArrayFrame: `Factoring.Aux.Copied.PLib.Cmd.run_loop_ar_preserved`.

- ECDLPDriverInputFrame: `ECDLP.L61.roundBody_input_frame`, `ECDLP.L61.drvZ_input_frame`, `ECDLP.L61.initialized_driver_append_input_frame`, `ECDLP.L61.reloaded_driver_append_input`.

- MachineInputRecordCode: `Factoring.Aux.Copied.PLib.outOf_eq_of_header_bits`, `Factoring.Aux.Copied.PLib.nextRecord_code`.

- MachineHistoryProducerBody: `TensorBoundaryBounds.reloaded_driver_append_history`, `Factoring.Aux.Copied.PLib.appendRecord_high_frame`, `ECDLP.L61.reloaded_driver_append_frame`, `TensorBoundaryBounds.staged_driver_append_history`, `ECDLP.L61.staged_driver_frame`, `ECDLP.L61.staged_driver_input`, `ECDLP.L61.stagedRecord_zero_tail`.

- MachineRecordOffset: `Nat.record_cell_lt_later_offset`.

- MachineHistoryProducerLoop: `TensorBoundaryBounds.historyProducerLoop_output`, `TensorBoundaryBounds.historyProducerLoop_cost`, `ECDLP.L61.historyProducerLoop_high_frame`.

- MachineHistoryProducerHeader: `Factoring.Aux.Copied.PLib.produceHistory_run`, `TensorBoundaryBounds.produceHistory_cost`, `TensorBoundaryBounds.produceHistory_output`.

Focused integration receipt: `lake build MachineHistoryProducerHeader` passed 9,688 jobs (producer-integrated-build.log/status). Initial module extraction omitted `open ECDLP.L61` in the header owner; restored the existing namespace context. No proof/model change or higher limits. Frozen full-project audit passed as recorded below.

The frozen full-project audit at d2d6418bc2d0652ed6b3186eaca98ddb394ada8e passed 2,585 declarations with zero trusted exceptions: 25 named laws and 5 generated declarations added to the previous 2,555, with no removals. All 9 archived logs passed SHA-256 round-trip verification.

## Producer acceptance and uniform source-cost integration (audit passed)

Structure above: PLib Cmd/St execution, encoded MachineDecompositionAnswer histories, and natural finite sums. Existing laws used unchanged: produceHistory_output, historyPositions_count/selected, Cmd.run_seq/run_setK, driver_append_bound_le_twice, and Finset.sum_le_sum.

Instance and order: prepareHistoryParser writes width, label limit and arity (exact source cost5); prepared history count/selection apply the existing parser to this state; produceHistory_accepted_count consumes actual producer records. Numeric step and finite-sum bounds consume the existing driver append bound. Six named laws and one command definition are integrated in three modules. These generic command/cost laws are upstream candidates for crypto-lean.

Assembly probes: PrepareHistoryParserProbe, ProducerStepBudgetProbe, PreparedHistoryCountProbe passed at default limits with standard axioms. The first producer-count probe failed due to a missing namespace opening; its log is retained. The corrected probe passed without changing the statement.

Missing components only: metadata initialization and sequential state refinement, plus linear overhead and finite-sum assembly. Inheritance table: scalar metadata by setSc; all history arrays by setSc_ar; produced records by produceHistory_output; accepted count/positions by historyPositions_count/selected; source step absorption by driver_append_bound_le_twice; total cost by sum_le_sum. No new loop/count/group-law proof.

Fidelity: metadata cost is5 source steps for fixed program parameters; it does not charge parameter/program construction. Prepared parser endpoints assume encoded history. The direct endpoint obtains that history from actual driver execution on represented input records and returns the count of decoder-accepted parsedLexLeast answers. It does not assert independence or logarithm recovery. Cost laws give the exact per-record sum+11 <= N*(2*D+31*M+83)+11 under explicit uniform length/output/driver bounds, not an unconditional scheduled rate. Keep, pointwise Orc, footprints, array separation and encoded-stream/offset premises remain explicit.

Full solver obligations retained: adaptive query generation using prior accepted count, explicit infinity rejection, charged input encoding, uniform program construction, bit simulation, collector/Howell/recovery composition, and complete expected runtime. Focused integrated build and full audit passed.

The frozen full-project audit at dd810b4abc83fe50718f14441af47befcd6eada2 passed 2,592 declarations with zero trusted exceptions: six named laws and 1 generated declarations added to the previous 2,585, with no removals. All 9 archived logs passed SHA-256 round-trip verification.

## Canonical scheduled producer/parser source execution (integration audit pending)

1. Structure: PLib Cmd/St, Keep/Orc, encoded histories, natural finite sums and AlongScheduleSubexponential on PrefixGrowingSchedule.
2. Existing laws: produceHistory_output/cost, historyPositions_cost, prepareHistoryParser_run, canonical oracle/encoding bounds, driver_bound_rate_transfer, root/draw envelopes, Nat.size laws and existing add/product rate closure. No new schedule or oracle model.
3. Instance: actual producer→metadata preparation→history parser over a represented same-bit-size canonical input stream. Producer outputs discharge parser record premises. Uniform threshold=max component thresholds; final rate constant=sum component constants+1.
4. Assembly: ScheduledProducerCostProbe, ScheduledPreparedParserCostProbe and ScheduledCombinedHistoryCostProbe passed at default limits with propext, Classical.choice and Quot.sound only. Integrated build and full audit pending; scratch checks are not full-audit evidence.
5. Missing components built: uniform producer source cost, prepared-parser cost, width/sum bounds, canonical batch contract and endpoint composition. Unused scratch transfer/intermediate endpoints omitted. No new decoder/loop/group-law proof.
6. Inheritance: command behavior from existing producer/parser contracts; Orc from canonical Conf theorem; length from canonical encoding law; root/width from Nat bounds; total rates by existing arithmetic closure. Generic cost laws are upstream candidates for crypto-lean; Nat width law is a Mathlib-style candidate.

| Module / declarations | Kind | Scope and inherited law |
| --- | --- | --- |
| MachineHistoryProducerCost / produceHistory_uniform_cost | Generic cost law | Actual producer cost + uniform sum budget; explicit represented input, Keep/Orc, footprint and M,D premises |
| MachineHistoryParserBudget / Nat.two_pow_size_succ_le_four, parser_uniform_sum_budget | Generic arithmetic laws | Nat.lt_size, pow_add and Finset sum monotonicity; 2^(sizeB+1)≤4(B+1), recordlength≤E |
| MachineHistoryPreparedCost / prepared_historyPositions_cost | Generic command law | Existing parser cost plus metadata preparation5 and sequence1 |
| PrefixCanonicalBatchOracle / prefix_canonical_batch_oracle | Instance endpoint | Canonical oracle and encoding length≤16(L+1); sufficiently large L, Gx, empty prefix, canonical coordinates |
| PrefixHistoryProducerCost / prefix_produceHistory_cost | Execution endpoint | Canonical oracle at4q, driver/draw rates at2q, linear overhead, actual producer; initialheader≤16(L+1) |
| PrefixHistoryParserCost / prefix_parser_budget_along_schedule, prefix_parser_batch_budget_along_schedule | Arithmetic endpoints | Root envelope, schedule≤L, size≤value, add/product closure; drawbudget×recordbudget+11N+25 |
| PrefixHistoryParserCost / prefix_actual_parser_batch_budget | Arithmetic endpoint | Actual minimal root, p≤2^L, explicit canonical draw allowance |
| PrefixHistoryParserCost / prefix_prepared_historyPositions_cost | Execution endpoint | Actual prepared parser; encoded count/header/offset/length and separation premises |
| PrefixHistoryExecutionCost / prefix_produceHistory_parsed_cost | Sequential endpoint | Actual producer records supply parser representation; outer run_seq and component rate bounds |

Fidelity: eleven declarations in seven modules, no new command definitions. Final theorem gives actual supplied-stream source runtime≤C*2^(L/q) for everyq≥1 with uniform threshold,C. Parameterp controls draw allowance; input moduli need only have bit sizeL, adequate for this source-cost statement. No precomputed answer-history premise or independently assumed fast oracle. Adaptive query formation, infinity conversion, paid initialization from St.init, complete uniform construction, relation independence, recovery and bit runtime remain separate obligations.

Proof engineering: broad simplification of concrete commands initially hit the default elaboration limit. Explicit command/state arguments, one outer run_seq rewrite and numeric-only arithmetic resolved it without raising limits or changing trust. All integrated proofs preserve the checked statements. Failed scratch logs retained. First proof-map append used the wrong working directory and made no edit; corrected from repository root.

Focused integration receipt: `lake build PrefixHistoryExecutionCost` passed 9,749 jobs. All seven extracted modules compiled without proof changes or new limits. The new width owner has only Mathlib module-style import warnings. Full frozen-project axiom audit remains pending.

Full integration audit receipt: frozen source `f6e3ec6bde5342e93800c972c32750584c35f5b4` passed 2,603 declarations, zero failures and zero trusted exceptions. Delta from 2,592: eleven named additions, no removals or generated additions. All 17 logs passed SHA-256 archive round-trip verification. See `lean/scheduled-history-audit-20261202.json` for source hashes, dependencies, unchanged overlays and log hashes. Earlier pending labels describe the pre-audit stage.

## Compiled active chord point circuit (integration audited)

The actual circuit computes a selected denominator inverse, chord slope, and both point coordinates. The point-addition endpoint proves nonsingularity of the decoded output and equality to the input point sum. Its premises are prime modulus, capacity `2*N <= 2^width`, represented reduced coordinate words, represented constants/modulus, a true active selector, a short Weierstrass curve, nonsingular inputs and distinct field X coordinates. No supplied slope or output-point premise remains.

The structural contracts require common input width and valid references. Total gates are `(58*w*w+3*w)*Nat.size(N-2)+87*w*w+147*w+6`; flattened output length is `2*w`. With `n` initial wires and `g` gates, execution takes at most `2+g*(2*n+2*g+5)+2*w*(n+g+3)` abstract list-evaluator steps. This does not count circuit construction, bit-level indexing or allocator cost. Range-only contracts hold with positive modulus, capacity and reduced input words even for inactive/exceptional cases; they do not assert point correctness for those cases.

Sources checked: pinned Mathlib Affine Formula/Point and ECDLP L30_Step; existing MachineBooleanNetlist and MachinePrimeModularGates contracts. KB unavailable: scripts/research-kb status reports no executable. No novelty claim. The group law is inherited through ECDLP.L30.stepC_iff and Mathlib's slope formulas.

Dependency order and declaration inventory:

| Module | Named laws | Definitions |
| --- | --- | --- |
| MachineModularSubtractionValue | 2 | 0 |
| MachineSelectedInverse | 4 | 1 |
| MachineSelectedQuotient | 6 | 1 |
| MachineChordSlope | 6 | 1 |
| MachineAffineX | 6 | 1 |
| MachineAffineY | 6 | 1 |
| MachineAffineCoordinates | 8 | 1 |
| MachineChordPoint | 5 | 1 |

Two scratch scaled-difference laws are omitted because the final circuit does not consume them. No primitive circuit, arithmetic algorithm, gate, dependency pin or trust exception changes. The generic contracts remain upstream candidates for the shared library.

Fidelity: semantic equality is active finite distinct-X chord addition only. Doubling, vertical lines, explicit infinity flags, selected total point addition, adaptive stream generation, paid loading, recovery and bit execution remain separate obligations. Focused and integrated checks passed; the completed frozen audit receipt is recorded below.

### Assembly and inheritance record

## Guarded affine-query arithmetic: selected inverse gate
1. Structure above: existing BooleanNetlist.CompiledWord/Gate/eval/runCompiled and PrimeModularGates.Word over ZMod prime N.
2. Existing laws: powerFactor (already compileWordMux(xs,ones)), compileWordMux_zip_value, compileInverse_value/lengths/valid, read_shiftRefs, eval_getD_old, eval_append and runCompiled_steps_le.
3. Instance: powerFactor selects actual denominator only on active branch, otherwise one; append existing inverse gates at shifted wire references. No new arithmetic algorithm or point representation is introduced.
4. Assembly probe SelectedInverseProbe.lean: value equals selected inverse (inactive1), exact gate/output lengths and inherited execution bound, then well-formedness before point consumer.
5. Missing component only: generic selected inverse composition. First consumer straight-line affine slope branches where inactive denominators can vanish. Active branch must supply nonzero proof; reduced/capacity/prime premises remain explicit. Upstream candidate BooleanNetlist owner.
6. Inheritance table: selection via powerFactor/mux law; shifted input preservation via eval_getD_old/read_shiftRefs; inversion via existing Fermat inverse; gate count additive; execution by general runCompiled_steps_le; validity via append plus component laws.
Assembly definition table: powerFactor as first block; compileInverse as second block with shifted constants/modulus/one references; list append joins gates, existing inverse outputs retained. Only semantic/length composition lemma opens this new composite to expose these two blocks; no existing composite algorithm is unfolded.
Fidelity: inactive branch still executes inversion of1, fully charged. Not a point addition theorem, infinity guard, adaptive collector or complete bitsolver. No proof-limit/trust changes. T7/draftPR6596 tracks work.
SelectedInverseProbe initial three laws PASS0, standard axioms. Wire-validity consumer now instantiates compileWordMux_wellFormed/outputs_in_range, compileInverse_valid and wellFormed_append; shifted old references inherit shiftRefs_valid. No independent validity induction. Exact gate count3w+(58w²+3w)*size(N-2), outputwidthw; runtime includes general list-netlist evaluation and output gathering, not just gate count. No point-level claim yet.

### Selected quotient composition gate
Structure: existing BooleanNetlist CompiledWord and runCompiled; reduced numerator Word and prime-field denominator Word. Existing laws: compileSelectedInverse four contracts, compileMul_nat/reduced/lengths/valid, eval_append, old-wire preservation, runCompiled_steps_le and ZMod.natCast_mod. Object: selected inverse of denominator then multiplication with shifted original numerator. Missing components: composition definition and natural-output law (first consumer value/range), then field value, exact size, reference validity and step bound. All generic owner candidates; no new inverse algorithm, field arithmetic or repeated circuit induction.
Assembly table: inverse block=compileSelectedInverse(ys); product block=compileMul(shift xs,shift modulus,inverse outputs); append gates and retain product outputs. Numerator is the reduced first multiplication operand; inverse output only supplies multiplier bits, so no new inverse-output-reduced lemma is required. Field value equals numerator/(active?denominator:1). Inactive arithmetic still executes and is charged. All capacity, primeness, input representation and active nonzero premises explicit; complete point semantics remain next consumer. Only composite composition/length/valid laws expose the new two-block definition.

### Distinct-coordinate slope circuit gate
Structure: BooleanNetlist CompiledWord over reduced prime-field words; existing WeierstrassCurve.Affine.slope law. Existing laws compileModSub_matches_modSubWord/nat/length/valid, selected quotient contracts, read_shiftRefs/read_shiftRefs_two/eval_getD_old, Mathlib slope_of_X_ne. Object: subtract y1-y2, subtract x1-x2 at shifted references, then selected quotient. Missing generic modSubWord field-value/reduced transport is first consumed twice here, so stated once in its owner; no duplicate local arithmetic proofs. Definition assembly table follows those three blocks, append gates and retain quotient outputs. Main semantics is selected denominator ratio; active case is Mathlib's slope. First consumer complete affine point addition with explicit infinity bit; doubling/inverse pairs remain separate branches. Input capacity/word reads/reduction and active x-inequality explicit. No new group-law proof. Scratch ChordSlopeProbe.lean; rate/cost cannot be claimed until exactsize/validity/step contracts checked.
ChordSlopeProbe value and two required generic subtraction laws now PASS0, standard axioms. Next endpoints use unchanged Mathlib slope_of_X_ne for the active case and component size/cost contracts for the actual three-block circuit. No geometric assumption beyond distinct field x-coordinates is needed for equality to the library slope expression; actual point addition will additionally need nonsingular represented points and branch selection. Size combines2*(24w+1) subtraction gates plus selected-quotientg; runtime inherits runCompiled_steps_le. Reference validity remains required before integration.
Chord slope value, Mathlib active slope endpoint, exactsize, steps and wirevalidity nowPASS0. Validity initially hit whnf limit while simplifying the concrete composite; explicit num/den/quotient block aliases and purelengtharithmetic resolved it withoutlimits. Outputreduced law is next directconsumer invariant: use numerator subtraction representation + selectedQuotient_reduced; denominator neednotbe interpreted for this range-only claim. This avoids duplicating full semantic slope proof and retains only necessary hypotheses.

## Coordinate-update reuse gate
1. Structure: existing CompiledWord/eval and PrimeModularGates.Word; Mathlib Affine.Point and ECDLP.L30.StepC.
2. Inherited laws: compileScaledDifference_value/lengths/valid, modMulWords_value/reduced, modSubWord_value/reduced; L30.stepC_iff and stepL27_iff_stepC for eventual semantic endpoint.
3. Object: existing compileScaledDifference, not a new coordinate algorithm. Its field and output-range contracts permit chained coordinate arithmetic.
4. Probe: CoordinateUpdateProbe.lean appends two generic component contracts to the checked chord batch. A separate anonymous assembly example consumes StepC directly through stepC_iff.
5. Missing pieces: compileScaledDifference_field and compileScaledDifference_reduced, upstream candidates in BooleanNetlist owner, first consumer coordinate update. Field proof rewrites exact output by value law, then subtraction and multiplication laws; range proof uses subtraction range after multiplication range. No new definition or group-law proof.
6. Inheritance: output representation compileScaledDifference_value; field operations modular word laws; reducedness modular range laws; lengths/validity existing unchanged; point semantics L30.stepC_iff.
Fidelity: these contracts concern one existing arithmetic component only, not yet an assembled point adder or end-to-end ECDLP. Inputs k,x reduced, arbitrary y bits, explicit width capacity. Existing circuit executes and its existing length/runtime framework remains applicable.

## Compiled affine X-coordinate gate
Six fields: (1) existing BooleanNetlist.CompiledWord and modular Word; (2) compileMul_value, compileModSub_matches_modSubWord, read_shiftRefs(_two), eval_append and eval_getD_old; (3) three existing blocks square slope, subtract first X, subtract second X; (4) AffineXProbe exact representation theorem, followed by field/range/count consumers; (5) missing composition only, generic upstream BooleanNetlist candidate, first consumer full affine coordinates; (6) multiplication/subtraction semantics inherited, shifts preserve old inputs, append executes blocks, range/field by modular laws, runtime by general runCompiled_steps_le.
Assembly table: square=compileMul(l,l); left=compileModSub(square,x1) at square offset; result=compileModSub(left,x2) at cumulative offset. Definition appends those gates and returns final outputs. Representation proof opens this composite only to apply three component contracts; no prior law describes this new wiring. Field/range laws consume representation without reopening. Claim limited to given slope word; does not establish slope, group membership, complete point addition or ECDLP. Explicit capacity and reduced slope/X inputs for arithmetic meaning.
X-coordinate size proof resolution: direct change on the concrete output forced recursive netlist reduction and timed out. Opening only compileAffineX via dsimp, then rewriting component gate/output lengths from outermost blocks inward succeeds at default limits. Future count proofs use this order. Add validity and steps declarations: generic CompiledWord component contracts (compileMul_valid, compileModSub_valid, wellFormed_append, shiftRefs_valid), same first consumer and scope. Validity proof joins three known blocks, runtime theorem instantiates runCompiled_steps_le with proven lengths. No additional algorithm or hypotheses hidden.

## Compiled affine Y-coordinate gate
1 Structure: existing CompiledWord/eval and modular Word, first consumer two-output affine coordinates.
2 Laws used: compileModSub_matches_modSubWord, compileMul_value, read_shiftRefs(_two), eval_append/getD_old; modular field/range laws; component lengths/validity and runCompiled_steps_le.
3 Instance: delta(xA-xS), product(l,delta), subtraction(product,yA), existing blocks with cumulative shifts; generic BooleanNetlist upstream candidate.
4 Assembly probe AffineYProbe.lean: exact word output before field/range/count/validity contracts. Source formula yS=l*(xA-xS)-yA. No new group law.
5 Missing component: this three-block composition only; prior X component supplies represented reduced xS, prior slope supplies represented reduced l. Point membership and exceptional cases remain outside.
6 Inheritance/assembly: delta via compileModSub; product via compileMul of shifted original l and delta output; result via compileModSub and shifted original yA. Append gates, final output refs; preservation via shift laws. Exact output representation opens definition once; all arithmetic results consume representation. Counts open only outer composite and rewrite component contracts; validity proven symbolically then transported by simplification. Fidelity: given-slope Y-update, not complete addition or ECDLP, capacity and reduced inputs explicit.

## Two-output affine coordinate composition gate
Six fields: CompiledRows 2 (existing, no new representation); existing compileAffineX/Y_value and lengths, shift/append laws; object X block followed by Y block consuming X output and shifted old inputs; AffineCoordinatesProbe exact representation then lengths as assembly probe; missing wiring composition only, owner BooleanNetlist upstream candidate, first consumer actual point-addition endpoint; semantics inherited from X/Y contracts, preserved X via read_shiftRefs, outputs Fin2 existing vector, costs append and flattenRows. Definition: x=compileAffineX; y=compileAffineY at x offset, xs=x.outputs; gates x++y; outputs ![shiftRefs x.outputs y.length,y.outputs]. Value law opens composite solely to replace two component representations and preserve X. Fidelity: given slope, six arithmetic blocks, no chord/doubling/infinity selector yet. No group arithmetic rederived.
Coordinate composition missing generic interface discovered: eliminating a concrete Fin2 output vector causes Lean to unfold recursive netlists while comparing branch goals. Build readOutputs_pair over arbitrary wires/reference lists/output lists, using two supplied read contracts, before its first coordinate consumer. Owner BooleanNetlist, generic law, uses only Fin2 case elimination; no algorithm or model change. Then instantiate it with the two checked component read contracts. This avoids repeating vector-selection rewrites on concrete circuits. Gate structure List/Fin2/readOutputs; theorem finite function case split; instance two output words; assembly with arbitrary lists; missing selection transport only; inheritance fin_cases and supplied equalities.

## Combined coordinate field and point-addition endpoint gate
1 Structures: CompiledRows2, modular words, ZMod field and existing WeierstrassCurve.Affine.Point.
2 Existing laws: compileAffineCoordinates_value; modMulWords_value/reduced; modSubWord_value/reduced; ECDLP.L30.stepC_iff with existing Mathlib slope/addX/addY formulas.
3 Instance: decoded actual two circuit outputs, with represented reduced inputs and capacity. No new coordinate representation, no assumption that output is already a point.
4 Probe: field theorem gives both coordinate equations, second referring to actual decoded X; endpoint combines these with nonsingular inputs, distinct X and supplied slope equality to derive output nonsingularity and point-addition equality.
5 Missing components: composite field contract and endpoint only; field proof consumes exact representation and modular laws without opening netlist. Endpoint instantiates existing group-law theorem, using CoordinateSemanticProbe checked assembly. Owner BooleanNetlist generic upstream candidate.
6 Inheritance: bits->words combinedrepresentation; word->field modular laws; nonsingularity/group equality stepC_iff. Hypotheses supplied slope (not yet wired chord), reduced all sourcewords, primeN for field, nonsingular bothinputs, shortWeierstrass coefficients zero, unequalX. No infinity/doubling or completeECDLP claim. No change to source algorithm.

## Combined coordinate cost and validity gate
Structures CompiledRows2/flattenRows and WellFormed. Existing contracts compileAffineX/Y_lengths/valid, shiftRefs_length/valid, wellFormed_append, flattenRows_outputs_length, runCompiled_steps_le; Fin.forall_fin_two transports two output contracts. Instance actual X then Y circuit already defined. Missing combined lengths/steps/validity/range only, generic upstream BooleanNetlist; first consumer chord point circuit. Assembly prove symbolic component counts and per-output lengths before simplifying only outer composite. Gate count sum, output2w after flatten, referencebounds from shift and append. Fidelity explicit abstract list-evaluator steps, not bit operations/allocator/compiler time. Range via exact representation and modular range laws, no new arithmetic.

## Actual chord point circuit gate
1 Structure: existing CompiledRows2/CompiledWord and WeierstrassCurve.Affine.Point over prime ZMod.
2 Laws used: compileChordSlope_lengths/reduced/affine_slope, compileAffineCoordinates_point_add, read_shiftRefs, eval_getD_old/eval_append/runCompiled_value.
3 Instance: slope block then coordinate block using slope.outputs and shifted original coordinates/modulus; append gates, return coordinate output refs. Selector retained for later guarded composition; semantic theorem requires selector=true.
4 Assembly: ChordPointProbe, construct Word width directly from actual slope output using existing outputlength, discharge range/slope using checked contracts, then apply pointaddition endpoint.
5 Missing component only: wiring and endpoint, generic upstream BooleanNetlist; first consumer guarded full affinepoint machine. No precomputed slope premise in final theorem. No new point representation.
6 Inheritance: slope from actual inversion circuit, reduced/represented Word from actual output, coordinates from existing compiled component, point semantics L30 inheritance. Fidelity: finite nonsingular distinctX inputs, prime/capacity/reducedwords, selectedactive; excludes doubling/vertical/infinity and complete ECDLP. All gateblocks execute, no free inactive branch or slope oracle.

## Full chord circuit cost/validity gate
Structure CompiledRows2 with flattened evaluator and WellFormed. Existing compileChordSlope_lengths/valid, compileAffineCoordinates_lengths/valid, shiftRefs laws, wellFormed_append, flattenRows_outputs_length and runCompiled_steps_le. Instance already-defined compileChordPoint (slope then coordinates). Missing lengths, abstractsteps, validity contracts; first consumer selected full point adder, generic upstream BooleanNetlist. Proof: component gatecounts add to (58w²+3w)*size(N-2)+87w²+147w+6; each outputw, flattened2w. Validity append, shifted original refs, valid slopeoutputs. Lengths/validity symbolic composition before simplification of outerdefinition; no unfolding primitive circuits. Fidelity no bitruntime or constructioncost, no extra prime/pointpremises for structuralcontracts; widthagreement and validinputrefs suffice.
Combined coordinate range law consumer: outputs must be reusable as reduced inputs for selected point arithmetic. Existing structure Word/CompiledRows2; theorem compileAffineCoordinates_value plus modMulWords_reduced/modSubWord_reduced; object both actual coordinate outputs. Missing generic range contract only. Proof replaces circuit output with existing exact word vector, uses two rangecontracts; Fin2 case split after representation eliminates circuits first. Explicit Npositive/capacity/reducedl,XA,XB,YA. No field/pointmembership or activebranch premise. Owns BooleanNetlist upstream. First consumer complete selected point update/range preservation.
Full chord range endpoint gate: same existing CompiledRows2 and actual slope Word construction as semantic endpoint; compose compileChordSlope_reduced and compileAffineCoordinates_reduced after shiftpreservation. Missing endpoint only, first consumer selected fullpoint updater. No primality, selectortruth, distinctX or nonsingularity needed for range-only claim. Npositive/capacity and represented reducedfourcoordinates suffice. Inactive and exceptional branches still execute; this law certifies bounded words, NOT point correctness for those branches.

Focused integration result: `lake build MachineChordPoint` passed 9,715 jobs at default proof limits. The full-project axiom audit passed; see the completed receipt below.

### Completed frozen integration audit

The frozen integration audit passed: 2653 theorems, zero failing and zero trusted exceptions. Relative to the previous 2,603-theorem audit, the delta is exactly 43 named laws and 7 generated declarations, with no removals. All 148 tracked source modules built; the focused MachineChordPoint build passed 9,715 jobs. Source commit: `8f07eadecdd7008c90050d3aab1094b43746305e`. The receipt records source and verification-tool hashes, pinned dependencies, six unchanged dependency overlays, and archived log checksums. Lean: `leanprover/lean4:v4.35.0`; Mathlib: `cfc55fc58714a59dc06e6e79edc6d1d95140d3c2`. No separate lean4checker executable was available.

Two earlier execution attempts were interrupted (TTY exit 129 and a detached process without completion status). Neither is counted as a pass. The completed run used non-interactive foreground execution on the same frozen source. See [lean/chord-audit-20261202.json](lean/chord-audit-20261202.json).

### Formal claim fidelity

Names below have namespace `TensorBoundaryBounds.BooleanNetlist`. The receipt above covers every listed law.

| Claim | Lean theorem | Scope and limits |
| --- | --- | --- |
| Actual decoded chord output equals the input point sum | `compileChordPoint_point_add` | Active selector; prime field; short Weierstrass curve; nonsingular finite inputs with distinct X; represented reduced words and explicit capacity. The circuit computes its own slope. |
| Exact gate count and two width-sized outputs | `compileChordPoint_lengths` | Common input widths; this counts gates, not compiler construction work. |
| Valid circuit references | `compileChordPoint_valid` | All initial references/constants/selectors in bounds and common widths. |
| Explicit list-evaluator step bound | `compileChordPoint_steps_le` | Abstract existing evaluator cost; not a bound on bit-level execution or allocation. |
| Both outputs remain reduced | `compileChordPoint_reduced` | Positive modulus, capacity and represented reduced source words. Does not establish point semantics for inactive or exceptional branches. |

The six-field assembly record and inheritance chain above identify the existing arithmetic contracts, Mathlib formulas and ECDLP.L30.stepC_iff used as stated. The new generic composition contracts are upstream candidates. No new axiom, admission, native trust exception or proof-limit increase is introduced. Doubling, vertical and infinity branches, the complete adaptive driver, paid loading, recovery and bit execution remain open.


## Compiled finite nonvertical doubling (full audit passed)

The circuit computes its tangent numerator, selected quotient, and both output coordinates. The semantic endpoint supplies nonsingularity of the actual decoded output and equality to P+P. It requires a prime modulus, short Weierstrass coefficients, represented reduced X/Y/a4 words and constants, capacity 2*N <= 2^w, an active selector, a nonsingular input and Y != negY(X,Y). There is no supplied slope or output-point premise. Vertical tangents and infinity are excluded.

Dependency order: MachineModularAdditionValue (one field-transport law), MachineTangentNumerator (zip representation and six numerator contracts, one definition), MachineTangentSlope (six contracts, one definition), generalized nonvertical endpoint in MachineAffineCoordinates, then MachineDoublePoint (five contracts, one definition). The existing distinct-X endpoint retains its statement and specializes the nonvertical endpoint. Twenty new named laws and three definitions are integrated; all generic circuit contracts are upstream candidates. Existing arithmetic primitives, group laws, dependency pins and trust exceptions are unchanged.

| Claim | Lean endpoint | Scope and difference | Evidence |
| --- | --- | --- | --- |
| Actual doubled output equals P+P | compileDoublePoint_point_add | Active finite nonvertical short-Weierstrass input, prime modulus and explicit representations/capacity | Full frozen audit passed; see lean/double-audit-20261202.json |
| Gate count g=(58*w*w+3*w)*Nat.size(N-2)+116*w*w+155*w+4, two output words of width w | compileDoublePoint_lengths | Common input widths; construction cost excluded | Same |
| At most 2+g*(2*n+2*g+5)+2*w*(n+g+3) steps | compileDoublePoint_steps_le | Existing list evaluator; bit arithmetic and allocation refinement excluded | Same |
| Reference validity | compileDoublePoint_valid | Common widths and bounded input references | Same |
| Both decoded output words are below N | compileDoublePoint_reduced | Positive modulus, capacity and represented reduced inputs; no point-correctness claim on exceptional inputs | Same |

Focused integration: lake build MachineDoublePoint completed 9717 jobs. Scratch source and all twenty axiom checks are recorded in double-focused-20261202.json. Full frozen proof gate: 2676 theorems, zero failing, zero trusted exceptions. Delta: twenty named laws and 3 generated declarations, no removals. All 152 tracked source modules built; focused build passed 9717 jobs. Source commit 800a3019c32804526a986f54e911d2f05a8893e0. Receipt records all project source hashes, verification tools, pinned dependencies, six unchanged overlays and archived-log checksums. Separate lean4checker unavailable. Pinned Lean v4.35.0, Mathlib cfc55fc58714a59dc06e6e79edc6d1d95140d3c2, ECDLP d1deb5abe008e981206ed58cbd83012b6afc3740; six prior dependency overlays retained.

Point membership and addition inherit Mathlib nonsingular_add and Point.add_some. Tangent formula inherits slope_of_Y_ne. Exact circuit representation, shifts, gate counts and list execution inherit the existing compiler contracts. Sources are those pinned library declarations; no novelty claim. KB wrapper unavailable as recorded previously.

Total addition still needs infinity flags and actual branch selectors. Adaptive query generation, paid loading, recovery, bit execution, uniform construction and the subexponential relation-generation bound remain open.

### Assembly and inheritance record for doubling

## Tangent numerator circuit gate
Dependencies: existing compileMul and compileModAdd; generic zip-input representation helper immediately before the numerator consumer; modular-add field transport immediately before numerator field endpoint. Structure existing CompiledWord, Word width, ZMod. Laws compileModAdd_matches_modAddWord/readZip_left/right, compileMul_value, read_shiftRefs, eval_append/getD_old, modAddWord_nat/nat_lt and modMulWords_value/reduced. Instance Mathlib slope_of_Y_ne numerator 3*x^2+a4 for short Weierstrass. Assembly probe TangentNumeratorProbe: square, doubled square, tripled square, add coefficient; exact words first, field/range/count/validity next. Missing only this composition and representation/field transport, generic BooleanNetlist/PrimeModularGates upstream owners. Inheritance table: square compileMul; each add compileModAdd with readZip transport; original inputs preserved by shift; field cast inherits modAddWord_nat; range inherits nat_lt; group law not touched. Source choice repeated addition avoids constant3<N premise. First consumer selected tangent slope (divide numerator by modular2*y, inactive denominator1).
Composite opening only exact output theorem and structural counts/validity. No existing law covers new wiring; arithmetic endpoints consume exact representation. Generic zip helper adds no algorithm: same compileModAdd xs.zip ys, inferred equalwidth from word representations. Field helper is cast of existing nat contract. Scope does not assert point addition until actual slope feeds the checked nonvertical endpoint.

Numerator validity elaboration investigation: explicit component aliases, explicit append arguments, inferred proof types and symbolic final block all still timed out while elaborating final WellFormed composition. Next focused remedy locally marks the existing recursive WellFormed predicate irreducible during this contract-only proof, so elaboration must use wellFormed_append and primitive validity laws instead of expanding gate lists. This changes transparency only, not a proposition, kernel checking, trust or limits. Scope local to the namespace; retain only if kernel check succeeds.

Numerator validity resolution: generalizing the local let alias result did not rewrite the concrete compileModAdd expression in its supplied contract; the final application still expanded List.zip174796 times and CompiledWord.outputs308224 times. Generalize the EXACT compileModAdd expression appearing in hr, then the preceding gate-list prefix in hr/hv3. Compose symbolic WellFormed contracts and transport back via equalities. This passes at default limits; the failed local-irreducibility experiment was removed. No transparency or limit changes remain. Generic appendValid is a local partial application of the existing wellFormed_append law, not a new declaration. Failed-v1..v11 retained; diagnostic successful run retained separately. Clean final source removes tracing and is rechecked.

## Selected tangent slope assembly gate
1. Existing CompiledWord, reduced Word width, prime ZMod, Mathlib short-Weierstrass slope.
2. Use compileTangentNumerator_value/field/reduced, compileModAdd_zip_value and modAddWord_field/nat_lt for 2y, compileSelectedQuotient_value/reduced, eval/read shift laws.
3. Instance numerator circuit followed by denominator 2y followed by selected quotient. Existing selector sanitizes inactive denominator to1.
4. TangentSlopeProbe exact field ratio with active=>2y!=0; then specialize Mathlib slope_of_Y_ne for actual tangent. Probe is not a full point adder.
5. Missing wiring/semantic composition only, generic BooleanNetlist upstream candidate; first consumer nonvertical point endpoint. Range/count/reference contracts must follow before integration.
6. Inheritance: numerator actual circuit contracts; denominator existing addition; quotient existing selected inversion/multiplication; all originals and numerator preserved through gate shifts. Capacity and reduced X/Y/coefficient/constants explicit. No assumed slope input. Source short-Weierstrass (3x²+a4)/(2y); all branches execute. Group law remains existing Point.add_some.

Tangent slope semantic endpoint: specialize checked ratio to selector=true, represented coefficient=A4, short-Weierstrass zero a1/a2/a3, and Y!=negY(X,Y). Existing slope_of_Y_ne rfl supplies the formula; same premise yields2Y!=0 through negY and sub_ne_zero. No extra characteristic assumption or supplied slope. Generic field endpoint, first consumer actual doubled point.

## Full tangent slope structural and range contracts
Existing CompiledWord/WellFormed, no new circuit. Counts compose compileTangentNumerator_lengths, compileModAdd_length/outputs_length, compileSelectedQuotient_lengths; steps instantiate runCompiled_steps_le. Range composes numerator reducedness and exact representation with compileSelectedQuotient_reduced, preserving original inputs by shift. This range endpoint needs no represented Y or one word, primality or active selector because the multiplier bits may be arbitrary; explicit positiveN/capacity/reducedX,A suffice. Wire validity composes existing component contracts, with symbolic generalized component expressions if elaboration tries to unfold. First consumer compiled doubled point using actual slope word of proven outputwidth. Generic owner BooleanNetlist, same assembly and source as preceding slope definition. Expectedcount is (58w²+3w)*size(N-2)+58w²+59w, to check against component laws.

## Actual doubled point assembly gate
Existing CompiledRows2 and Affine.Point over prime ZMod. Existing compileTangentSlope_lengths/reduced/affine_slope provide an actual Word width slope and its semantic contract. Existing compileAffineCoordinates_point_add_nonvertical consumes that word with the same represented X/Y input on both sides, using Point.add_some/nonsingular_add. Definition is slope gates then coordinate gates; no precomputed slope or output-point premise. Anonymous nonvertical semantic assembly already checked; DoublePointProbe checks actual instances with explicit capacity/reducedness/representedcoefficient/active/nonsingular/nonvertical premises. All shifts inherit read_shiftRefs/eval_getD_old; gateappend inherits eval_append. Missing only wiring and endpoint, generic BooleanNetlist upstream. Point-addition membership/equality remain the library's, not re-derived. First consumer selected total pointadder. Vertical tangent and flagged infinity remain separate cases.

Full doubledpoint structural gate: existing CompiledRows2/flattenRows. Sum tangent and coordinate block lengths; inherit runCompiled_steps_le, WellFormed append, shift reference bounds. Expectedg=(58w²+3w)*size(N-2)+116w²+155w+4 and2w flattenedoutputs. Validity uses explicit symbolic component equations BEFORE composing, applying the prior exact-expression-generalization lesson. No point/primality conditions for structural contracts; explicit reference bounds and common width. First consumer total selected pointadder; bitruntime/compilerconstruction remain outside abstract evaluator bound.

Full doubledpoint range endpoint: existing actual slope Word from lengths, compileTangentSlope_reduced, compileAffineCoordinates_reduced after shifts. No prime, active, coefficient-equals-curve or point-membership premises: positiveN/capacity, represented reducedX/Y/A,ones/modulus suffice for boundedwords. This gives range even inactive/verticalcases, not point correctness there. Firstconsumer selectedtotalpointadder and iteration.


## Complete point-addition integration — 2026-12-03

This section supersedes the preceding statements that infinity branches and total point addition remain unproved. The five new modules assemble coordinate tests, branch flags, selectors, coordinate choices, and the total point adder. They contain 31 named laws and six definitions. They are generic BooleanNetlist upstream candidates; they do not change the existing curve group or arithmetic primitives.

| Claim | Lean endpoint | Exact scope | Verification |
| --- | --- | --- | --- |
| Actual decoded returned point equals the input sum | compilePointAddition_point_add | Prime ZMod, short Weierstrass curve, represented reduced coordinates/coefficient/constants/ones/modulus, capacity; nonsingularity only when each input finite flag is true. Returned finite flag selects a nonsingular output equal to P+Q, otherwise P+Q=0 | Focused scratch checks and integrated build pass; full audit passed; see lean/point-audit-20261203.json |
| Returned finite flag is true exactly when P+Q is nonzero | compilePointAddition_finite_iff_sum_ne_zero | Same curve/input hypotheses; no coefficient or ones representation needed for flag-only semantics | Same |
| Actual returned coordinate words follow computed arithmetic and original-input choices | compilePointAddition_coordinates | Common input widths only; actual compiled prefixes, no assumed output coordinates | Same |
| Gate count g=2*(58*w*w+3*w)*Nat.size(N-2)+203*w*w+360*w+23 and output widths 1,w,w | compilePointAddition_lengths | Common widths; both arithmetic branches execute and are charged; compiler construction cost excluded | Same |
| At most 2+g*(2*n+2*g+5)+(1+2*w)*(n+g+3) steps | compilePointAddition_steps_le | Existing list evaluator, not bit-runtime or allocation refinement | Same |
| Reference validity and reduced coordinate outputs | compilePointAddition_valid, compilePointAddition_reduced | Validity requires bounded inputs/common widths. Range requires positive modulus/capacity and represented reduced inputs; finite flag is excluded from coordinate range | Same |

Proof chain: coordinate tests compute field equality and sum-zero; ten Boolean gates compute branch and finite flags; actual chord and doubling blocks execute; three paired muxes select arithmetic and identity coordinates. Coordinate transport inherits existing mux/shift laws. Chord and doubling point endpoints inherit the pinned curve library. Equal X and nonvertical inputs imply equal Y by Mathlib Y_eq_of_Y_ne. Infinity inputs use the group identity; vertical pairs use the checked finite-flag/group-zero equivalence. No branch flags, slopes, output points, or successful relations are assumed.

Pinned Lean v4.35.0; Mathlib cfc55fc58714a59dc06e6e79edc6d1d95140d3c2; ECDLP d1deb5abe008e981206ed58cbd83012b6afc3740. Six existing dependency overlays are unchanged. All 31 focused axiom checks use standard axioms, with no admissions or increased limits. Scratch receipt: point-addition-group-focused-20261203.json. Full frozen proof gate: 2713 theorems, zero failing, zero trusted exceptions. Delta: 31 named laws and six generated equations, no removals. All 157 tracked source modules built; focused build passed 9724 jobs. Source commit 15afa063faaa7d1c213e123bb75999985928e478. Receipt records project source hashes, verification tools, pinned dependencies, six unchanged overlays and archived-log checksums. Separate lean4checker unavailable.

Remaining: adaptive query generation, paid loading, witness recovery, bit execution and uniform construction, and the critical subexponential relation-generation bound. Point addition alone is not an ECDLP solver.

### Point-addition assembly and inheritance record
## Actual zero-selector field contract
Structure: existing CompiledWord zero-test circuit, Bool and prime-field word interpretation (no primality needed). Theorems used unchanged: compileZero_scalar, PrimeModularGates.zeroBits_correct, ZMod.val_eq_zero and val_natCast_of_lt. Object: actual output wire0 after compileZero f t inputs, with represented false/true constants and decoded input<N. Assembly probe: rewrite the scalar output by the compiler contract, identify zeroBits with natural decode=0, then transport the reduced natural through ZMod.val. Missing only the circuit-to-field endpoint; generic BooleanNetlist upstream candidate immediately consumed by actual dx/sy selectors. Inheritance: bit execution/count/validity remain compileZero contracts, zero semantics zeroBits_correct, field representation ZMod.val_eq_zero; no curve or group theorem changes. New theorem kind endpoint, no new definition. Same actual word can detect dx=0 and sy=0 after existing modular subtraction/addition field/range contracts. Scope only positive/reduced field representation; no attack bound.


## Compiled coordinate equality assembly
Structure existing CompiledWord and reduced Word width interpreted in ZMod N. Existing laws compileModSub_matches_modSubWord, modSubWord_value/reduced, compileZero_field_iff and sub_eq_zero. Definition joins compileModSub and compileZero at shifted false/true references, returning the existing singleton zero-test output; no new syntax or semantic datatype. Generic BooleanNetlist upstream owner. Assembly chain: evaluate appended gates; substitute zero-test contract; substitute actual subtraction output representation; substitute modular subtraction field law; apply sub_eq_zero. Missing only this wiring endpoint; first consumer actual same-X branch selection. Count follows compileModSub_length/outputs_length and compileZero_length:25*w+2gates,onebitoutput; steps inheritrunCompiled_steps_le; validity appends existing validity with symbolic components. No primality needed, NeZeroN/capacity/reduced words and represented modulus/constants explicit. Field equality is computed, not an input premise.


## Compiled coordinate sum-zero assembly
Same existing structures and zero-test contract as coordinate equality; substitute compileModAdd_zip_value and modAddWord_field/nat_lt for subtraction. Definition is compileModAdd xs.zip ys then shifted compileZero; endpoint actualselector=true iff X+Y=0. In a short Weierstrass curve this is the vertical Y condition, applied only together with same-X and finite flags later. Count14w+w+1=15w+1; singletonoutput, genericrunCompiledsteps and appendedvalidity. Explicitcapacity/reducedwords/representedconstants remain. This is a second genuinely required selector operation, not a repackaged field law. No group-law reproving.


## Point branch flag primitive gate
Existing structure BooleanNetlist.Gate/CompiledWord, Bool and existing list evaluator. This is missing primitive logic, not a curve-specific group law. Definition composes ten existing AND/XOR/OR gates: both finite; not sameX; active chord; finite sameX; not sumZero; active double; vertical; not vertical; either finite; finite output. Existing truth wire supplies negation. Output references [7,4,0] are respectively chord-active,double-active,output-finite. Target predicates are a&&b&&!sameX, a&&b&&sameX&&!sumZero, (a||b)&&!(a&&b&&sameX&&sumZero). Each is an existing Boolean object; no new wrapper or state machine. Assembly probe evaluates primitive gates and readOutputs using Op.apply/eval laws, with explicit shifted input references. Missing only fixed wiring; generic BooleanNetlist owner, firstconsumer selected total point-adder. Inheritance: count listlength10; stepsrunCompiled_steps_le for3outputbits; validityWellFormed with boundedtruth/inputrefs. Openingthisprimitive only in itsvalue/length/validitylaws is necessary because no existinglaw names this missing gate list; consumers usecontracts. No curve semantics claim until actual testedcoordinates/finiteflags are composed with existing pointlaws.


## Actual point selector composition gate
Existing CompiledWord over BooleanNetlist, represented reduced coordinate words over ZMod N and finite-input bits. Compose existing compileCoordinateEquality, thencompileCoordinateSumZero on shifted Yinputs, thencompilePointBranchFlags. Dependencies are the thirteen checked scratch laws and three definitions. Target usesactualcomputed coordinate tests, no supplied sameX/sumZero premise. Field predicates appear only in output semantics: decide(XA=XB),decide(YA+YB=0). Chain: append evaluator law; branch primitive contract; preserve originalfiniteflags/truth through shifts; equality/sumzeroiffcontracts converted toBoolean equality usingBool.eq_iff_iff anddecide_eq_true_eq. Alltestscomputedregardlessoffiniteness; countall40w+13gates. ExistingrunCompiledsteps andappendvalidity owncosts/wires. GenericBooleanNetlistupstreamcandidate immediatelyconsumedbytotalpointadder. No groupclaimuntilactualpointbranchesselected. Structuralcontracts needcommonwidth/bounds, fieldsemanticsneedsreducedrepresentedcoordinates/capacity/NeZeroN. Thisisassemblyofmissingprimitiveoperations, notnewfieldlaw.


## Coordinate-pair choice assembly gate
Structures existing CompiledWord,CompiledRows2,List Bool,Word width; no newpointrepresentation. Laws used unchanged compileWordMux_value/readZip_left/right, eval_append/read_shiftRefs,readOutputs_pair,compileWordMux_length/outputs_length/wellFormed/outputs_in_range,runCompiled_steps_le andflattenRows_outputs_length. Definition composes Xwordmux thenYwordmux withshiftedselect/inputs; returnshiftedXoutputsandYoutputsusingexistingFin2rows. Missinggenericzip-valuehelperbuiltimmediatelybeforefirstconsumer, genericBooleanNetlistupstreamowner. Assemblyprobeactualoutputvectorofif-selectedoriginalwordlists; consumersmustuse thiscontractinsteadunfoldingmux. Length6w,twooutputsofwidthw; validitysymbolicblocks; reducednessinheritsselectedinputrange. Circuitworksforarbitrarybits/nofieldpremises, laterpointselectioninheritsMathlibpointcases. Firstconsumeractualchord/doubleandidentitycoordinatechoices. Opening onlynewwiringinitsownercontracts; primitiveWordMuxremainsclosed.

Correction before completion: compileWordMux_zip_value already exists in MachineBooleanNetlist at line1029 and matches the required contract. Removed redundant scratch declaration; inherited existing helper. For output lengths, use Fin.forall_fin_two before Matrix.cons_val_zero/one, avoiding constructor-index normalization.


## Complete point-addition circuit assembly gate
Structure existing CompiledRows3 with row0finiteflag(onebit),rows1/2coordinates(widthw); underlying Affine.Point semanticobject. Components actualPointSelectors,ChordPoint,DoublePoint,andthreeCoordinateChoiceblocks. Order:S,C,D,M=double-active?D:C,A=finiteB?M:inputA,B=finiteA?A:inputB. Shiftalloriginalreferencesbyexactprecedinggatecounts; retainSfinite-outputwire0throughsuffix. ThisdefinitionisexistingpartsjoinedbygateappendandshiftRefs,notastatemachine. GroupsemanticendpointwillinheritPoint.add_some,Point.add_of_Y_eq,Y_eq_of_Y_ne,zero_add/add_zero; untilthatendpointchecked,reportonlyimplementedwiringandcheckedstructuralcosts. Existingactivefinitechord/doubleassemblyprobesalreadychecked, andchoiceoutputcontractschecktransport. Missingglobalbranchcompositionandwiringcontracts; conditionalinputnonsingularitymustnotberequiredforinfinitydummycoords. CostcountsBOTHarithmeticbranchesandallthreechoices; provisionalg=2*(58w²+3w)*size(N-2)+203w²+360w+23. No fieldtheoremreproved; genericBooleanNetlistownerupstreamcandidate. Firstconsumermachinequerydriver.


## Complete-circuit reference validity gate
Existing WellFormed and referencebounds predicates. Generalize EXACT six compiledcomponentexpressions tosymbolicS/C/D/M/A/Bbeforecomposition. Existingcomponent_validcontracts andshiftRefs_valid supplyeverybound; commonwidthproofs inheritcomponent_lengthslaws. Soutputsaredefinitionally[7,4,0], so deriveboundsforliteral7/4/0 fromSvalidoutputcontract, notfromoutputcount. Actualsuffixfiniteflagoffsetinheritsbound0afterS. AppendWellFormedcontractswithwellFormed_append; sumlengths onlyfortransportingstore sizes. No arithmetic/field/curvepremisesneeded. Firstconsumerfullpointsemantics/driver. Groupoperations untouched. Completecircuit remainsnamedassembly; boundedreferences do not imply pointcorrectness.


## Complete coordinate range preservation gate
Existing CompiledRows3 actualoutputcoordinates, reducedWordwidth, decode andexistingcomponent_reducedcontracts. Scopeonlyrows1/2; finiteflagrow0neednotbe<NwhenN=1. PositiveN/capacity/reducedXA/XB/YA/YB/A4,representedones/modulus/false/trueconstants; arbitraryfiniteflags, noprime/nonsingular/activepremise. Assembly: chordoutputrange afterS; doubleoutputrange afterSC; preserveCoutputs throughD; selectD/C ranges; selectoriginalA viaread_shiftRefs(SCDM); selectoriginalB viaread_shiftRefs(SCDMA). Componentoutputwidths inheritlengthslaws. Prefixconstant/wordpreservation inheritsread_shiftRefs/eval_getD_old onwholeprefix, normalizedonlybyList.length_append/eval_append. NewgenericBooleanNetlistendpoint, firstconsumerpointrepresentation/iteration. No new arithmeticbounds/groupfacts. Fullpointsemanticendpointremainsseparate.


## Actual returned finite-flag semantics gate
Existing CompiledRows3 outputrow0 andBool. First structuralendpoint: actualrow0wordequals singletonS-outputwire0, forarbitraryinputs; inherit eval_getD_old ofthewholeC/D/M/A/Bsuffixand eval_append. Generalizesixcomponents andnormalizeoffsetequations beforehp program-equality transport. No newcircuitdefinition. SecondendpointinstantiatescompilePointSelectors_value withrepresentedreducedcoordinates/capacity/NeZeroN andextractsSoutputwire0 via actualoutputs[7,4,0] andcongrArg(List.getD2false). Expectedfinitepredicate(a||b)&&!(a&&b&&decide(XA=XB)&&decide(YA+YB=0)). No arithmeticpointsemanticsassumed; coefficient/onewordsneednorepresentationpremiseforthisflag-onlyclaim. Firstconsumerfullgroupcaseproof. Existingpointgroupzero lawstillseparate. GenericBooleanNetlistendpoint, noprimitivereproof/no limits.


## Actual finite flag versus group sum endpoint
Structure Mathlib Affine.Point additivegroup overprimeZModN, shortWeierstrasscoefficients, inputpoints representedbydependent-if finiteflag thenPoint.some else0. Existingtheorems add_eq_zero_iff_eq_neg,Point.neg_some,Point.some.injEq,negY,eq_neg_iff_add_eq_zero,andPoint.some_ne_zero. Newendpoint appliesactualcompilePointAddition_finite_value andthoseexistinglaws; no groupfactreproved. Localzeroiffchain rewritesP+Q=0 toP=-Q, tocoordinateequality/negY, toshortcurveXequal andYsumzero. Conditionalnonsingularityonlywheninputfinite. Assemblyprobeisendpointwiththesecontracts; fieldprimehypothesis explicit. Missingonlylinkfromactualflagword[true] tosumneqzero. GenericBooleanNetlistowner, firstconsumerfullreturned-pointsemanticproof. Doesnotassertreturnedcoordinatesyet.


## Exact returned coordinate words gate
Existing CompiledRows3/2 and list-valuedCoordinateChoice_value. Statement referencesactualcomputedselectors/chord/doubleprefixesandoriginalinputs, notsuppliedoutputs. Withcommoninputwidths, actualrows1/2equalnestedchoices: finiteA? (finiteB? (Sdoubleflag4? Dwords:Cwords):Awords):Bwords. Circuitdefinitionunchanged. InheritthreeChoice_valuecontracts, componentlengthsforpairwisealignment, get/read_shiftRefs onprefixstores, eval_append. Generalizesixcompiledexpressions andnormalizesoffsetequations; hp assemblyequalitykeepsfinaltransportoverabstractgate lists. Firstconsumerfullpointgroupendpoint. Missingonlywiringtransport; nofield/curvepremises, noarithmeticalgorithmreproved. CoordinatefieldinterpretationwillinherittheseexactwordequalitieswithactualC/Dpointcontracts.

## Decoded full group endpoint gate
Structure Mathlib WeierstrassCurve.Affine.Point over prime ZMod with short coefficients. Existing Point addition/identity laws, Y_eq_of_Y_ne and checked compileChordPoint_point_add / compileDoublePoint_point_add. Actual finite flag word decides output representation; output coordinates are decoded actual rows1/2. Conditional nonsingularity of inputs only on true input flags. Endpoint proves if returned flag=[true], the decoded nonsingular output equals P+Q; otherwise P+Q=0. Inherit actual coordinates theorem, finite_iff_sum_ne_zero, selector_value, prefix word/constant preservation and existing arithmetic contracts. Chord case distinct X; doubling case same X and nonvertical derives equal Y from existing curve equation lemma. No arithmetic/group law reproved, no supplied correct output or supplied branch flags. Generic BooleanNetlist owner, consumer scheduled driver. Word widths from represented input lengths. This proof opens no new circuit composite beyond existing actual S.outputs identity [7,4,0].

Focused integration: lake build MachinePointAddition completed 9724 jobs. The initial split-module build missed the existing modular-addition helper import; importing its owner fixed it without changing proofs. Full frozen proof gate: 2713 theorems, zero failing, zero trusted exceptions. Delta: 31 named laws and six generated equations, no removals. All 157 tracked source modules built; focused build passed 9724 jobs. Source commit 15afa063faaa7d1c213e123bb75999985928e478. Receipt records project source hashes, verification tools, pinned dependencies, six unchanged overlays and archived-log checksums. Separate lean4checker unavailable. lean4checker is unavailable in this environment.


## Prepared binary point runner integration — 2026-12-03

Dependency order: MachinePointBinaryExecution (three laws, no definitions), MachinePointInput (ten laws, five definitions), MachinePointBinarySemantics (one law, no definitions). The 14 laws and five definitions instantiate existing Word/Counted/CompiledRows/BitNetlist and Affine.Point structures. No arithmetic primitive, interpreter or group law is replaced. Generic interfaces remain upstream candidates.

| Claim | Lean declaration | Exact scope and exclusions | Evidence |
| --- | --- | --- | --- |
| Flattened rows have representable binary references | flattenRows_reference_fit | Existing well-formed gates and per-row reference bounds; address width Nat.size(n+g) | Focused scratch and integrated build pass; full audit passed; see lean/binary-audit-20261203.json |
| Binary point execution returns actual row words | compilePointAddition_binary_value | Common input widths and bounded references; no curve hypotheses for execution equivalence | Same |
| Binary interpreter counter | compilePointAddition_binary_steps_le | Parsing, traversal and gathering for actual encoded point circuit; construction/encoding/templates excluded | Same |
| Exact prepared flag/word layout and copying counter | preparePointInput_value, preparePointInput_steps, pointInput_read, pointInput_flags | Four flag bits then seven existing width-bit words; 7*(width+2)+7 operations. Source acquisition and constant generation excluded | Same |
| Actual prepared binary result is a group-sum record | runPointBinaryWords_point_add | Returns some(finite::X++Y), X/Y width-bit words. When finite, decoded coordinates are nonsingular and equal P+Q; otherwise sum zero. Prime short curve, capacity, reduced coordinates/coefficient, exact one/modulus words and coefficient match; input nonsingularity only when input finite | Same |
| Prepared runner cost includes copying | runPointBinaryWords_steps_le | Copying plus existing binary interpreter, with n=7*w+4, g=2*(58*w*w+3*w)*Nat.size(N-2)+203*w*w+360*w+23, k=Nat.size(n+g). Bound 7*(w+2)+7+3+g*(4*k+10+2*(5*k+3)*(n+g+1))+(1+2*w)*(2*k+5+(5*k+3)*(n+g+1)) | Same |

Input words are XA,XB,YA,YB,A4,one,modulus. The first four bits are false,true,finiteA,finiteB. All records are assembled from actual computed output rows; no supplied output point or supplied arithmetic branch is assumed. Reference-fit inherits valid_netlist_reference_fit; exact execution/counter inherits runEncodedNetlist_encode_value/steps; copying inherits prepareInputWords and copyInputBits; group meaning inherits compilePointAddition_point_add. Output width inherits compilePointAddition_lengths.

The full frozen gate passed. The previous completed audit is 2713 theorems at source 15afa063faaa7d1c213e123bb75999985928e478. Scratch receipt point-record-focused-20261203.json covers all 14 laws with standard axioms and default limits. Lean v4.35.0, Mathlib cfc55fc58714a59dc06e6e79edc6d1d95140d3c2, ECDLP d1deb5abe008e981206ed58cbd83012b6afc3740 and six prior overlays are unchanged.

Source-word acquisition, constant generation, compilation, encoding and public templates, physical allocation and instrumentation arithmetic remain excluded. The history driver still receives preloaded queries. Adaptive query generation/loading, witness recovery, uniform construction and the critical subexponential relation-generation bound remain open.

### Binary runner assembly records
## Actual point-addition binary execution gate
Existing CompiledRows, flattenRows, BitNetlist and Counted runner. Use valid_netlist_reference_fit, runEncodedNetlist_encode_value/steps and flattenRows_value unchanged. Missing generic bridge: per-row output bounds imply flattened output bounds, then actual point-addition validity supplies it. No new executor or cost model. Choose address width Nat.size(wires.length+actual gate count), inherited reference fit. Binary result is some(flatten(actual rows)); point semantics inherited from checked row contracts. Explicit binary counter charges parsing, wire traversal and output gather; materialized input acquisition/copying, circuit compilation, bit encoding, template construction and physical allocation excluded. First consumer coordinate-query generator/loader; driver currently accepts preloaded records, so no direct driver closure claim. Endpoint structural hypotheses common widths and all referenced original wires in range; no field/curve hypotheses for execution equivalence. Second endpoint substitutes actual checked gate count and1+2w outputs into existing binary counter. Generic row bridge upstream candidate and point instance endpoint. No new arithmetic or group proof.

## Canonical materialized point-input gate
Existing Word width, Counted copyInputBits/prepareInputWords/packInputWords, CompiledRows3 and compilePointAddition. Concrete input layout [false,true,finiteA,finiteB] then seven materialized words XA,XB,YA,YB,A4,one,modulus. Read-only original input references4+i*width+j. Definition compositions use existing word pack/copy and compiler; no new list-copy algorithm or cost model. Word order follows actual point-adder arguments. Source flag convention truefinite inherited prior circuit. Exactinputvalue/length/read/constants and referencebounds inherit packInputWords_getD/length, word_ofFn_getD, List.ofFn andexistingcopycontracts. Counter7*(width+2)+7 includesexistingworddispatch/copy plusfourflagprefixandcomposition. Canonical compiledpointinstance immediatelyconsumesrefs/validity; binaryrunner willconsume preparedvalue with existing3scratchbinarylaws. No claim of loading from external coordinates: input words already materialized; generating one/modulus words, compiling, encoding/templates andphysicalallocationremainexcluded. GenericBooleanNetlistinstance/endpoints, firstconsumeractualpreparedbinarypointrunner. Missingonlywiring/representation; no new arithmetic/group proof.

## Prepared binary point record semantic gate
Existing Bool, Word width, Affine.Point group and actual runPointBinaryWords. Endpoint: exists finite Bool and two width-bit coordinate words, actual returned binary list is some(finite::X++Y); finite=true implies nonsingular decoded coordinates whose Point.some equals represented P+Q, else P+Q=0. Input7words alreadymaterialized, explicitone/moduluswords, reducedcoordinate/coefficientwords,capacity,shortcurve/primemodulus,coefficientmatch; nonsingularity conditional only on inputflags. Reuse pointInput_flags/read, existingactualcompilePointAddition_lengths/finite_value/point_add and runPointBinaryWords_value. Outputwords constructed from actual row reads and inherited lengths; finite bit computed by existingcoordinatepredicateflag law. No guessedoutputpoint, no mathematicalgrouplawproof. Samebinaryrunner andcostcounterunchanged. Missingonlyrecordtransport, BooleanNetlistinstanceendpoint, nextconsumerpointquerygeneration/loader. Generalizeexactcanonicalcompiledprogram incontracts before finaltransport to avoid recursivecircuitunification. Outputlistshape/proof from List.ofFn three/flatten, no newserializationformat.

Focused integrated build: lake build MachinePointBinarySemantics passed 9727 jobs. No theorem or definition changed from the checked scratch batch. Full frozen audit passed; lean4checker remains unavailable.

Full frozen proof gate: 2732 theorems, zero failing, zero trusted exceptions. Delta: 14 named laws and five generated equations, no removals. All 160 tracked source modules built; focused build passed 9727 jobs. Source commit a85c89bf6715334ec5afdc48485e010d628eef29. Receipt records project source hashes, verification tools, pinned dependencies, six unchanged overlays and archived-log checksums. Separate lean4checker unavailable.
The first interrupted attempt is preserved separately in the receipt and is not counted as a passing audit.


## Counted query and serialization integration — full audit passed
The integrated batch contains 34 named laws and 15 definitions in six modules. The prior complete frozen audit was 2732 declarations at a85c89bf6715334ec5afdc48485e010d628eef29. The integrated build and full frozen gate passed.

Dependency order: MachinePointRecordInvariant → MachinePointRecordParser; generic MachineCountedPointComposition; both feed MachinePointScalarAdapter → MachinePointQuery. MachineQueryEncoding separately consumes existing bit-word and canonical source encoding laws. Generic record, counted-composition and encoding interfaces are upstream candidates. No existing arithmetic, interpreter, curve group law or format is replaced.

| Claim | Declaration | Exact scope / exclusions |
| --- | --- | --- |
| Actual binary point outputs remain reduced | runPointBinaryWords_reduced, runPointBinaryWords_closed_point_add | Positive modulus, capacity, reduced input words and exact one/modulus; group endpoint additionally prime short curve and coefficient/nonsingularity premises |
| Typed parsing is paid | parsePointRecord_words, runPointBinaryParsed_point_add | Exact fixed-width words; parser4w+5, wrapper overhead4w+6. Shape already materialized |
| Binary scalar execution | point_binary_scalar | Actual parsed binary adder, zero/base/bits supplied; output represents decode(bits) times base; cost length*(2D+3)+1 with D proved for actual adder |
| Four-tag evaluation | point_binary_tag_evaluation | Actual composition equals pinned evG; field modulus and group-annihilating modulus distinct; bits decode to canonical tag values |
| Planted selection and scalar | point_binary_planted_shift | Binary address traversal charged; table and address supplied, address decodes to idx(history); natural sampled nu only |
| Complete query point and infinity flag | runPointQuery_spec | Actual result equals evG(tags)+plantedShift(history); reduced words; finite flag true iff query nonzero. Actual accepted-count/address generation not yet composed |
| Canonical query serialization | encodeQueryInput_value, encodeFiniteQuery_value/steps_le | Actual word bits converted to exact source encB; finite guard; bound35w+24. Driver memory loading remains separate |

Query bound: sum(tag bit lengths)*(2DT+3)+4*(DT+4)+(5*address.length+3)*(f+1)+nuBits.length*(2DP+3)+DA+6. All three constants are obtained from proved actual component bounds, not supplied fast-oracle hypotheses. Bit and list operation counters do not include physical allocation, circuit compilation/encoding/templates, source acquisition or uniform whole-program construction. Factor-base construction, random sampling/encoding, accepted-row count/address generation, serializer-to-Cmd memory loading, complete collector/Howell/recovery and complete expected runtime remain open. No full solver or measured speedup claim.

Source fidelity: L114_Main samples natural nu in range nu0; L116.plantedShift is used at its integer cast. L114.evHom_intCast supplies tag semantics; L61.encB supplies exact five-number/prefix encoding. Point.some_ne_zero supplies the infinity flag equivalence. Existing scheduled decomposition source and bit-stack bounds are already proved; do not describe those as missing.

Pinned Lean v4.35.0; Mathlib cfc55fc58714a59dc06e6e79edc6d1d95140d3c2; ECDLP d1deb5abe008e981206ed58cbd83012b6afc3740; six prior dependency overlays unchanged. No new axioms, native proofs or limits. Focused source receipt point-query-encoding-focused-20261203.json records all34 laws; separate lean4checker unavailable.

### Query assembly and inheritance records
## Reduced actual binary point output gate
Structure: existing Word width, CompiledRows 3, Counted binary runner and List append equality. Existing theorem used unchanged: compilePointAddition_reduced; execution equality runPointBinaryWords_value; width contract compilePointAddition_lengths; List.append_inj transports actual returned coordinates. Object: canonicalPointAddition on existing materialized seven-word input. Assembly probe has arbitrary finite,X,Y output words and actual runner equality; proves wordNat X<N and wordNat Y<N. Missing component only range transport; no arithmetic proof, new executor or representation. Inheritance: input flags/read from pointInput_flags/read, output widths from compilePointAddition_lengths, output bytes from runPointBinaryWords_value, range from compilePointAddition_reduced. Generic BooleanNetlist endpoint/upstream candidate. First consumer repeated binary point additions for four-tag scalar evaluation and planted shift. Exact source query L114.trans ev(tag)+shift(history); evG evaluates four scalar multiples, L116.plantedShift uses accepted-row count and integer nu. Dependency order range endpoint then stronger semantic endpoint by existing point-add endpoint plus range endpoint. Assembly no new cost, no field primeness for range alone, 0<N/capacity/reduced inputs/exact one+modulus remain. Source acquisition, uniform construction and full adaptive loop still excluded.

## Counted typed point record parser gate
Structure: existing splitBitPrefix/Counted and Word (length-indexed List Bool subtype). Parser is composition: flag pattern, first split, second split, require empty suffix; returned coordinate subtypes use generic split success length law, with proof erasure and no additional coordinate conversion. Existing laws splitBitPrefix_append and splitBitPrefix_steps_le provide exact valid cost and all-input bound. Missing generic split success length built immediately before parser consumer, no duplicate copying primitive. New parser rejects empty, short and trailing records, inherits exact widths. Six fields: BooleanNetlist/List structures; listed split laws; point record as Bool × Word × Word; arbitrary shape,X,Y,finite assembly checked; only success-length and parser composition missing; inheritance flag pattern/splits/empty suffix/proof subtypes. Scope explicit prebuilt shape list, symbolic operation counts; constructing shape and physical allocation remain excluded. Order success length→parser→canonical parse→all-input cost→runner composition. Consumer scalar iterator needs actual reusable typed words from actual bytes rather than uncharged take/drop. Generic parser/upstream candidate. No group or arithmetic reproof.

## Counted binary scalar fold gate
Structure AddMonoid, existing nsmul/decode and Counted optional computations. Existing laws add_nsmul, mul_nsmul, two_nsmul, zero_nsmul, one_nsmul. Bits existing LSB-first decode. Composition recursively evaluates tail, applies supplied counted adder to double, optionally adds base. Generic partial adder with representation predicate over semantic group. Missing counted-fold law preserves representation and bounds cost by bits.length*(2*D+3)+1 under valid adder D bound; generic BooleanNetlist upstream candidate, first consumer parsed point runner. Assembly arbitrary AddMonoid/R/adder, no concrete curve unfolding. Existing decode cons law and nsmul laws supply semantics; adder contracts supply cost,3dispatch steps per successful bit. Zero/base/bits already materialized; their acquisition excluded. Next instance assembles seven words from tuples and uses actual parsed runner. Signed planted scalar remains separate. No new wrapper structure or group algorithm proof.

## Counted linear combination / tag evaluation gate
Structure AddCommMonoid, finite sums, existing countedBinaryScalar/addPointRecords/PointRecordRep. Use countedBinaryScalar_spec and Fin.sum_univ_succ, actual addPointRecords_rep/uniform_cost. Composite evaluates each scalar term then adds it to tail combination; fixed-count Fin array is existing input convention. Empty result supplied valid zero. Generic contract bounds cost by sum of bitlengths*(2D+3)+n*(D+4)+1, counting scalar's base1 plus joining dispatch3 and one addition. Missing finite composition law built before concrete point instance, no scalar/group proof rederived. Concrete Fin4 endpoint identifies result with ECDLP.L114.evG by existing evHom_intCast and ZMod.natCast_zmod_val, Int.natCast_zsmul. Input bits are materialized and explicitly decode to tag.val; no source conversion or random sampling cost claimed. Inheritance: eachscalar prior theorem; eachsum actualpointadder; canonicaltaglift pinned Ev law; finite sums standardMathlib. Generic upstream candidate; final ECDLP instance only. Signed plantedshift and acceptedcount selection remain subsequent.

## Binary-address planted record selection gate
Source checked L114_Main.round_failure_le samples nu in Finset.range nu0 (natural cast to integer); L116_Row.plantedShift uses idx(history)<f then nu•FBidx else0. Natural scalar kernel is sufficient for sampled branch; no arbitrary signed claim.
Structure Counted optional record lookup over List α; existing zeroAddress/predAddress with semantic/length/cost laws. Bool-only readBinaryWire cannot return typed point tuples or distinguish out-of-range fromfalse. Missing generic optional record lookup uses SAME address primitives, new traversal only; generic upstream candidate that could subsume Bool specialization. No duplicated bit arithmetic. Predicate overtable entries inherited PointRecordRep. Record lookup shares selectedtuple; subsequent scalar adder copies words via existing charged input preparation. Bound(5*address.length+3)*(table.length+1); addressgeneration/tablematerialization excluded. Assembly generic α value=getElem?decodeaddress, allinputcostbound. Then selected-record scalar:missingrecord→validzero elsecountedBinaryScalar; genericrepresentationlaw immediatelyinstantiatedwithactualpointadder. LinkcanonicalList.ofFn table/getElem? tosourceplantedShift withaddressdecode=acceptedcount andscalardecode=nu. No free tablelookup, no new factorbasegeneration or acceptedcount computation claimed. Dependencies lookup→selectedscalar→source shift endpoint. Existing group laws reused.

## Concrete collector query composition gate
Structure Counted optional point records and PointRecordRep over Affine.Point. Existing laws point_binary_tag_evaluation, point_binary_planted_shift, addPointRecords_rep and uniform_cost. Compose actualtag computation, actual selectedplanted computation, actualbinaryadder; charge3dispatch on success, explicit failurebranches. No new scalar/group algorithm. Endpoint actualreturnedrecord represents evG V hM tags + L116.plantedShift FB idx (nu:integer) history, exactly sourceL114.trans query. Uniform cost constants DT/DP/DA come from provedcomponentbounds, independentofrecords/tags/history. Bound sumscalarbits*(2DT+3)+4*(DT+4)+(5addrlen+3)*(f+1)+nubitslen*(2DP+3)+DA+6. No freecomponent runtime assumptions. Source acquisition/encoding, acceptedcountandaddressgeneration, factorbasetableconstruction, fullcollectorloop/loading anduniformprogramconstruction remainexcluded. Assembly consumer entirelyexistingcomponentcontracts, explicitinputs/exclusions retained. Firstconsumerqueryloader/infinityrejection.
Infinity guard consumer: PointRecordRep_finite_iff uses existing Point.some_ne_zero and the representation predicate; actualquery endpoint exposes finite=true iff represented query nonzero. This is representation transport, not a new elliptic-curve fact. It supplies future loader rejection condition.

## Counted canonical query-word serialization gate
Source L61.encB =block(prefix) then blocks of encodeNat p,a,b,x,y. ExistingpointwordsfixedwidthLSB; canonicalencodeNat strips highzeros. Existing theorem Factoring.Aux.Trial.encodeNat_two_mul_add and encodeNat_eq_nil_iff giveexactnormalization recurrence, useasstated. Missing countedhighzerotrim primitive recursivelynormalizestail, discardsfalsewithnilotherwisecons;chargefourdispatch/test/outputunitsperbit+1base. ProvesvalueencodeNat(decodebits),linearsteps,outputlength≤inputlength. Next countedblockwriter onto suppliedsuffix usesexistingblock_cons,copy-by-cons (twooutputcells perbit),3stepsperbit+1terminator. No newencodingformat orNatdivision. Compose trim+blockwriter beforequerywordsconsumer; inputwordscarryactualbits, no unchargedNatencoding. Assembly arbitraryListBool andsuffix; upstreamgenericBitIO laws. Next serialize fiveinputwords+emptyprefix andinfinityguard. Full Cmd/St bridge, physicalallocationandinputacquisition remainoutside.

Focused integrated build: lake build MachinePointQuery MachineQueryEncoding passed 9733 jobs. All six modules compiled on the first integrated attempt. Full frozen proof gate: 2794 theorems, zero failing, zero trusted exceptions. Delta from 2732: 34 named laws and 28 generated equations, no removals. All 166 tracked source modules built; focused build passed 9733 jobs and prepush parity passed. Source commit cdae761670d78c7414a2298536f2b73b0d445e1d. The receipt pins sources, tools, dependencies, six unchanged overlays and archived-log checksums. Separate lean4checker unavailable.

Audit receipt: lean/query-audit-20261203.json. This run completed without interruption. The newer coordinate bridge and prepared-loader scratch probes are not part of this frozen audit.

Scope clarification: existing scheduled decomposition source and bit-stack execution bounds are already proved. Uniform construction, adaptive query generation/loading and complete collector/recovery runtime remain separate.


## Audited runtime stack serialization and valid gate evaluation

The eight MachineRuntime modules implement canonical word/query serialization,
binary address primitives, preserving wire lookup, all-input prefix parsing,
loaded operand execution and valid encoded gate execution. Gate cost includes
both template copies, both parses/lookups, opcode dispatch, Boolean operation,
left-result storage and workspace cleanup: (12a+24)w+22a+28 source stack steps.
The valid gate result matches runBinaryGate and, with representable references,
evalGate. Already-loaded inputs and scratch conditions remain explicit. Arbitrary
malformed-gate rejection, flat input loading, the netlist loop, point arithmetic
runtime composition and full collector/recovery execution remain open.

Full frozen audit:2904 theorems,0failing,0trusted; delta80named+30generated,
no removals from2794. All174 modules built; focused build9716jobs and all112added
declaration foundations checks passed. Source0981aa9cddb2cf5d2a1a17836f62857bbc073ab2.
The runtime audit receipt pins sources/tools/dependencies and six unchanged overlays;
13archived logs passed SHA-256 round-trip checks. Separate lean4checker unavailable.
See RUNTIME_STACK_PROOF_MAP_20261203.md for the inheritance/fidelity inventory.
This is no complete ECDLP solver or measured speedup claim.
