$HistoryLength = 0;
l9Root = DirectoryName[$InputFileName];
Get[FileNameJoin[{l9Root, "vendor", "GroupMath", "GroupMath.m"}]];
Get[FileNameJoin[{l9Root, "source", "BFSSGroundStateBootstrap.wl"}]];
l9Level[word_List] := Total[BFSSGroundStateBootstrap`BFSSFieldLevel /@ word];
l9Key[x_] := IntegerString[Hash[x, "SHA256"], 16, 64];
l9SourceID = l9Key[FileHash[#, "SHA256"] & /@ Join[
  {FileNameJoin[{l9Root, "source", "BFSSGroundStateBootstrap.wl"}],
   FileNameJoin[{l9Root, "common.wl"}], FileNameJoin[{l9Root, "worker.wl"}]},
  Sort@FileNames["*.m", FileNameJoin[{l9Root, "vendor", "GroupMath"}]],
  {FileNameJoin[{l9Root, "vendor", "GroupMath", "pre_computed_data"}]}
]];
l9Atomic[path_, value_, format_] := Module[{tmp = path <> ".tmp-" <> ToString[$ProcessID]},
  If[Export[tmp, value, format] === $Failed, Return[$Failed]];
  RenameFile[tmp, path, OverwriteTarget -> True]; path
];
l9Inventory[base_: 8, target_: 9, plus_: True] := Module[
  {old, all, groups, words, gaugeWords, qWords, tasks = {}, add, mult, psd = {}, id, summary},
  old = BFSSGroundStateBootstrap`Private`operatorOccurrences[base/2];
  all = BFSSGroundStateBootstrap`Private`operatorOccurrences[target/2];
  groups = GatherBy[all, #["Irrep"] &];
  add[kind_, payload_] := AppendTo[tasks, <|"Kind" -> kind, "Payload" -> payload|>];
  words = Select[BFSSGroundStateBootstrap`BFSSWords[target],
    l9Level[#] > base && BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[#] > 0 &&
      !(plus && # === ConstantArray["Psi", 6]) &];
  Do[add["cyclicity", w]; add["hermiticity", w], {w, words}];
  gaugeWords = Select[BFSSGroundStateBootstrap`BFSSWords[target - 3],
    l9Level[#] > base - 3 && BFSSGroundStateBootstrap`BFSSInvariantMultiplicity[#] > 0 &];
  Do[add["gauss", w], {w, gaugeWords}];
  qWords = Select[BFSSGroundStateBootstrap`BFSSOperatorWords[target - 1/2],
    l9Level[#] > base - 1/2 && OddQ[Count[#, "Psi"]] &];
  Do[
    mult = Total@Cases[BFSSGroundStateBootstrap`Private`wordDecompositionCached[w],
      {{0, 0, 0, 1}, n_} :> n];
    Do[add["qward", {w, j}], {j, mult}], {w, qWords}];
  Do[
    Do[
      If[(l9Level[g[[i, "Word"]]] > base/2 || l9Level[g[[j, "Word"]]] > base/2) &&
        !(plus && g[[i, "Word"]] === ConstantArray["Psi", 3] &&
          g[[j, "Word"]] === ConstantArray["Psi", 3]),
        add["psd", {g[[i]], g[[j]]}]],
      {i, Length[g]}, {j, Length[g]}], {g, groups}];
  tasks = Map[Append[#, "ID" -> l9Key[{l9SourceID, #}]] &, tasks];
  summary = <|"BaseLevel" -> base, "TargetLevel" -> target, "BaseIncludesPurePsi6" -> plus,
    "OldOperatorOccurrences" -> Length[old], "TargetOperatorOccurrences" -> Length[all],
    "TaskCount" -> Length[tasks], "TaskCountsByKind" -> Counts[Lookup[tasks, "Kind"]],
    "ComplexGramBlocks" -> (<|"Irrep" -> First[#]["Irrep"], "Dimension" -> Length[#]|> & /@ groups),
    "SourceID" -> l9SourceID, "Basis" -> "Native exact GroupMath channels, NormalizeAndSymmetrize=False",
    "Scope" -> "New cyclicity, reversal, Gauss, Q Ward and both triangles of new/cross Gram entries",
    "NotIncluded" -> "Basis alignment with old optimized caches, global elimination, SDP and source audit",
    "ExcludedExistingPsi6" -> plus|>;
  <|"Summary" -> summary, "Tasks" -> tasks, "Operators" -> all|>
];
