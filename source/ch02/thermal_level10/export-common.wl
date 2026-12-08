combineRows[terms_List] := Module[{constant, rules, merged, indices},
  constant = Total[(#[[1]] #[[2, "Constant"]]) & /@ terms];
  rules = Flatten[(Thread[#[[2, "Indices"]] -> (#[[1]] #[[2, "Coefficients"]])]) & /@ terms, 1];
  merged = If[rules === {}, <||>, Merge[Association /@ ({#} & /@ rules), Total]];
  indices = Sort[Select[Keys[merged], Together[merged[#]] =!= 0 &]];
  <|"Constant" -> Together[constant], "Indices" -> indices, "Coefficients" -> (Together[merged[#]] & /@ indices)|>
];
fixedRow[row_] := <|"Constant" -> (row["Constant"] /. assemblyX2 -> 2/5), "Indices" -> row["Indices"],
  "Coefficients" -> (row["Coefficients"] /. assemblyX2 -> 2/5)|>;
decimal50[value_] := decimal50[value] = Module[{n, digits, exponent, sign},
  check[NumericQ[value] && exact[value] && TrueQ[ComplexExpand[Im[value]] === 0], "real exact numeric export coefficient", value];
  If[value === 0, Return["0"]]; n = N[value, 55]; sign = If[n < 0, "-", ""];
  {digits, exponent} = RealDigits[Abs[n], 10, 50];
  sign <> ToString[First[digits]] <> "." <> StringJoin[ToString /@ Rest[digits]] <> "e" <> ToString[exponent - 1]
];
jsonRow[row_] := <|"Indices" -> row["Indices"], "Coefficients" -> (decimal50 /@ row["Coefficients"]), "RHS" -> decimal50[-row["Constant"]]|>;
jsonLine[stream_, value_] := WriteString[stream, ExportString[value, "RawJSON", "Compact" -> True] <> "\n"];
