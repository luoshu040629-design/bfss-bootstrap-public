(* Exact backend already used by the completed native level10 cache. *)
Get[thermalRoot<>"/tn-backend-bondorder.wl"];
runtimeSource=runRoot<>"/largeN-level10-fusion-invariant-bondorder-proof-20261125-v1";
Do[runtimeGate=Import[runtimeSource<>"/"<>gate,"RawJSON"];
 tnAssert[TrueQ[runtimeGate["Passed"]]&&runtimeGate["SourceID"]===l9SourceID&&runtimeGate["BackendID"]===$TNBackendID,"validated completed-cache runtime"],
 {gate,{"regression-result.json","canonical-migration-result.json","choicefix-bond-proof-result.json","overlap-proof-result.json","gram-pilot-summary.json","bondorder-hard945-result.json"}}];
$TNLegacyNumericReuse=True;
PrependTo[$TNLegacyCacheRoots,{runtimeSource,$TNBackendID}];
$TNInvariantOriginalBudget=0;$TNIntermediateLimit=2^20;
(* Preserve the public backend's packed-family-first ordering. *)
PrependTo[$TNLegacyCacheRoots,{runRoot<>"/largeN-level10-fusion-invariant-closed-proof-20261125-v1","391c00be8bcd959c6bdfac7310c95f000bbdb134fe5cef3445cc432d32ec1b88"}];
tnInstallBackend[];
$ThermalRuntimeID=FileHash[$InputFileName,"SHA256","HexString"];
