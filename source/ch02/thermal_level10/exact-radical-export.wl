(* Exact sparse sums of rational multiples of positive squarefree radicals. *)
squarefreePart[n_Integer] := Times @@ (First /@ Select[FactorInteger[n], OddQ[Last[#]] &]);
radicalTerm[t_] := Module[{square, d, q},
  If[MatchQ[t, _Integer | _Rational], Return[{1, t}]];
  square = Together[t^2];
  check[MatchQ[square, _Integer | _Rational] && TrueQ[square > 0], "coefficient is a real quadratic-radical monomial", t];
  d = squarefreePart[Numerator[square]] squarefreePart[Denominator[square]];
  q = Sqrt[square/d];
  check[MatchQ[q, _Integer | _Rational], "rational radical amplitude", {t, d, q}];
  q = Which[TrueQ[t > 0], q, TrueQ[t < 0], -q, True, check[False, "exact coefficient sign", t]];
  check[RootReduce[t - q Sqrt[d]] === 0, "exact radical reconstruction", t]; {d, q}
];
encodeRadical[c_] := encodeRadical[c] = Module[{expanded, pairs, grouped},
  If[c === 0, Return[{}]];
  expanded = Expand[c]; pairs = radicalTerm /@ If[Head[expanded] === Plus, List @@ expanded, {expanded}];
  grouped = SortBy[Normal[GroupBy[pairs, First -> Last, Total]], First];
  ({First[#], ToString[Numerator[Last[#]], InputForm], ToString[Denominator[Last[#]], InputForm]} &) /@
    Select[grouped, Last[#] =!= 0 &]
];
exactJSONRow[r_, meta_: <||>] := Join[meta, <|"Indices" -> r["Indices"],
  "Coefficients" -> (encodeRadical /@ r["Coefficients"]), "Constant" -> encodeRadical[r["Constant"]]|>];
