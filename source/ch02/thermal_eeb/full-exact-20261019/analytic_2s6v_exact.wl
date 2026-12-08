ClearAll[physicalGammaEvenCached];
physicalGammaEvenCached[k_Integer] := physicalGammaEvenCached[k] = Module[
  {g1, lower, spinMetric, spinMetricInverse, matrices, rules, inds, cov,
   perm, sign, wedge, covRules, entry},
  g1 = BFSSGroundStateBootstrap`Private`physicalGammaOneCached[];
  lower = Transpose[g1, {2, 1, 3}];
  spinMetric = N[
    BFSSGroundStateBootstrap`Private`invariantMetric["Psi"],
    Infinity];
  spinMetricInverse = Inverse[spinMetric];
  matrices = Table[lower[[i]] . spinMetricInverse, {i, 9}];
  (* Antisymmetrize explicitly: GroupMath's vector metric need not be
     diagonal, so an ordered product alone is not a Clifford k-form. *)
  wedge[{}] = IdentityMatrix[16];
  wedge[indices_List] := wedge[indices] = Chop[
    Total[Table[(-1)^(j-1) matrices[[indices[[j]]]] .
      wedge[Delete[indices, j]], {j, Length[indices]}]]/Length[indices],
    0];
  rules = Reap[
      Do[
        cov = Chop[wedge[inds] . spinMetric, 0];
        covRules = Most@ArrayRules[SparseArray[cov]];
        Do[
          sign = Signature[perm];
          Do[
            Sow[Join[entry[[1]], perm] -> sign entry[[2]]],
            {entry, covRules}],
          {perm, Permutations[inds]}],
        {inds, Subsets[Range[9], {k}]}]
    ][[2, 1]];
  SparseArray[rules, Join[{16, 16}, ConstantArray[9, k]]]
];
physicalGammaFourCached[] := physicalGammaFourCached[] = physicalGammaEvenCached[4];

analyticTwoSpinorSixVectorBasis[] :=
  analyticTwoSpinorSixVectorBasis[] = Module[
  {spinMetric, vectorMetric, gammaTwo, gammaFour, pairings, embed,
   channels0, channels2, channels4, channel6, chosen, remaining},
  spinMetric = SparseArray@N[
    BFSSGroundStateBootstrap`Private`invariantMetric["Psi"],
    Infinity];
  vectorMetric = SparseArray@N[
    BFSSGroundStateBootstrap`Private`invariantMetric["X"],
    Infinity];
  gammaTwo = SparseArray@N[
    BFSSGroundStateBootstrap`Private`physicalGammaTwoCached[],
    Infinity];
  gammaFour = physicalGammaFourCached[];
  pairings[{}] := {{}};
  pairings[list_List] := Module[{first = First[list], rest = Rest[list]},
    Flatten[Table[
      (Prepend[#, {first, rest[[j]]}] &) /@
        pairings[Delete[rest, j]], {j, Length[rest]}], 1]];
  embed[form_, formPositions_List, pairs_List] := Module[
    {tensor, labels},
    tensor = TensorProduct[form,
      Sequence @@ ConstantArray[vectorMetric, Length[pairs]]];
    labels = Join[formPositions, Flatten[pairs]];
    SparseArray@Transpose[tensor, Join[{1, 2}, labels + 2]]
  ];
  channels0 = embed[spinMetric, {}, #] & /@ pairings[Range[6]];
  channels2 = Flatten[Table[
    remaining = Complement[Range[6], chosen];
    embed[gammaTwo, chosen, #] & /@ pairings[remaining],
    {chosen, Subsets[Range[6], {2}]}], 1];
  channels4 = Table[
    remaining = Complement[Range[6], chosen];
    embed[gammaFour, chosen, {{remaining[[1]], remaining[[2]]}}],
    {chosen, Subsets[Range[6], {4}]}];
  channel6 = physicalGammaEvenCached[6];
  SparseArray@Join[channels0, channels2, channels4, {channel6}]
];

