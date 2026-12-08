Get[FileNameJoin[{DirectoryName[$InputFileName], "common.wl"}]];
Quiet[SetSystemOptions["ParallelOptions" -> "ParallelThreadNumber" -> 1]];
l9TaskValue[t_Association] := Switch[t["Kind"],
  "cyclicity", BFSSGroundStateBootstrap`Private`cyclicityEquationForWord[t["Payload"]],
  "hermiticity", BFSSGroundStateBootstrap`Private`hermiticityEquationForWord[t["Payload"]],
  "gauss", BFSSGroundStateBootstrap`Private`gaugeEquationForBase[t["Payload"]],
  "qward", BFSSGroundStateBootstrap`Private`spinorWardEquation @@ t["Payload"],
  "psd", BFSSGroundStateBootstrap`Private`positivityEntry @@ t["Payload"],
  _, $Failed];
l9RunTask[t_Association, output_String, seconds_Integer, bytes_Integer] := Module[
  {path, statusPath, saved, value, elapsed, messages, ok, status, report},
  path = FileNameJoin[{output, "entries", t["ID"] <> ".wxf"}];
  statusPath = FileNameJoin[{output, "tasks", t["ID"] <> ".json"}];
  If[FileExistsQ[path],
    saved = Quiet@Check[Import[path, "WXF"], $Failed];
    If[AssociationQ[saved] && Lookup[saved, "SourceID", ""] === l9SourceID &&
      Lookup[saved, "Task", <||>] === t && Lookup[saved, "Status", ""] === "generated",
      Return[<|"ID" -> t["ID"], "Kind" -> t["Kind"], "Status" -> "reused", "Seconds" -> 0|>]];
    Return[<|"ID" -> t["ID"], "Status" -> "invalid-existing-checkpoint"|>]];
  l9Atomic[statusPath, <|"ID" -> t["ID"], "Kind" -> t["Kind"], "Status" -> "running",
    "Kernel" -> $KernelID, "PID" -> $ProcessID, "Started" -> DateString["ISODateTime"]|>, "RawJSON"];
  Block[{$MessageList = {}},
    {elapsed, value} = AbsoluteTiming[
      TimeConstrained[MemoryConstrained[Check[l9TaskValue[t], $Failed], bytes, $Failed], seconds, $Aborted]];
    messages = ToString[#, InputForm] & /@ $MessageList];
  ok = FreeQ[value, $Failed | $Aborted | _Real | _Failure | Indeterminate | _DirectedInfinity];
  ok = ok && FreeQ[value, _BFSSGroundStateBootstrap`Private`positivityEntry |
    _BFSSGroundStateBootstrap`Private`cyclicityEquationForWord |
    _BFSSGroundStateBootstrap`Private`hermiticityEquationForWord |
    _BFSSGroundStateBootstrap`Private`gaugeEquationForBase |
    _BFSSGroundStateBootstrap`Private`spinorWardEquation];
  If[t["Kind"] === "psd",
    ok = ok && PolynomialQ[value, DeleteDuplicates@Cases[value,
      _BFSSGroundStateBootstrap`Private`bfssMoment, Infinity]],
    ok = ok && AllTrue[Flatten[{value}], MatchQ[#, _Equal | True] &]];
  status = If[TrueQ[ok], "generated", "failed"];
  If[status === "generated",
    saved = <|"Status" -> status, "SourceID" -> l9SourceID, "Task" -> t,
      "Value" -> value, "Seconds" -> elapsed, "WolframVersion" -> $Version|>;
    If[l9Atomic[path, saved, "WXF"] === $Failed, status = "write-failed"]];
  report = <|"ID" -> t["ID"], "Kind" -> t["Kind"], "Status" -> status,
    "Seconds" -> elapsed, "Kernel" -> $KernelID, "PeakKernelBytes" -> MaxMemoryUsed[],
    "Messages" -> messages, "Finished" -> DateString["ISODateTime"]|>;
  l9Atomic[statusPath, report, "RawJSON"];
  ClearSystemCache[];
  report
];
