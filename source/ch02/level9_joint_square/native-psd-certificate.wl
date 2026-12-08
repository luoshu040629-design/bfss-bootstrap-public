(* Numerical PSD check with a uniform absolute-accuracy guard and an explicit
   shifted Cholesky backward-error bound. The acceptance threshold is unchanged. *)
Clear[l9NativePSDCheck];
l9NativePSDCheck[input_, tolerance_, digits_Integer] := Module[
  {n, entries, accuracy, asymmetry, frozen, shift, factor, highFactor, highMatrix,
   residual, evaluationAllowance, lowerBound, result, maxAbs},
  maxAbs[v_] := Max[Append[Abs[Flatten[{v}]], 0]];
  If[!MatrixQ[input, NumericQ] || FreeQ[input, Indeterminate | _DirectedInfinity] =!= True,
    Return[<|"Passed" -> False, "Reason" -> "nonfinite matrix"|>]];
  n = Length[input];
  If[n == 0 || Dimensions[input] =!= {n, n} || digits < 400 || !TrueQ[tolerance > 0],
    Return[<|"Passed" -> False, "Reason" -> "invalid dimensions or precision"|>]];
  entries = Select[Flatten[input], # =!= 0 &];
  accuracy = Min[Append[Accuracy /@ entries, Infinity]];
  If[!TrueQ[accuracy >= 50],
    Return[<|"Passed" -> False, "Reason" -> "insufficient input absolute accuracy",
      "MinimumAbsoluteAccuracyDigits" -> ToString[accuracy, InputForm]|>]];
  (* Normalize each scalar before any matrix routine can coerce the whole array
     to its lowest relative precision. The original absolute error stays explicit. *)
  frozen = Map[SetPrecision[#, digits] &, input, {2}];
  asymmetry = maxAbs[frozen - ConjugateTranspose[frozen]];
  If[!TrueQ[asymmetry <= tolerance],
    Return[<|"Passed" -> False, "Reason" -> "Hermiticity threshold"|>]];
  (* Padding freezes the computed values; it does not assert extra input accuracy.
     The measured absolute input uncertainty is carried into the final bound. *)
  frozen = Map[SetPrecision[#, digits] &, (frozen + ConjugateTranspose[frozen])/2, {2}];
  shift = tolerance/2;
  factor = Quiet[Check[CholeskyDecomposition[frozen + N[shift IdentityMatrix[n], digits]], $Failed]];
  If[!MatrixQ[factor, NumericQ],
    Return[<|"Passed" -> False, "Reason" -> "shifted Cholesky not positive definite"|>]];
  highFactor = SetPrecision[factor, digits + 200]; highMatrix = SetPrecision[frozen, digits + 200];
  residual = maxAbs[ConjugateTranspose[highFactor] . highFactor - highMatrix - N[shift IdentityMatrix[n], digits + 200]];
  evaluationAllowance = If[accuracy === Infinity, 0, n 10^(-Floor[accuracy] + 2)];
  lowerBound = -shift - n residual - evaluationAllowance;
  result = <|"Passed" -> TrueQ[lowerBound >= -tolerance],
    "Method" -> "shifted Cholesky, checked at higher precision with absolute backward-error allowance",
    "Dimension" -> n, "WorkingPrecisionDigits" -> digits,
    "MinimumAbsoluteAccuracyDigits" -> ToString[accuracy, InputForm],
    "HermiticityResidual" -> ToString[N[asymmetry, 30], InputForm],
    "PositiveDiagonalShift" -> ToString[N[shift, 30], InputForm],
    "HigherPrecisionFactorizationMaximumResidual" -> ToString[N[residual, 30], InputForm],
    "InputEvaluationOperatorErrorAllowance" -> ToString[N[evaluationAllowance, 30], InputForm],
    "NumericalMinimumEigenvalueLowerBound" -> ToString[N[lowerBound, 40], InputForm],
    "OriginalAbsoluteTolerance" -> ToString[N[tolerance, 30], InputForm],
    "ExactIntervalCertificate" -> False|>;
  result
];
