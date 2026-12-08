(* Assemble the same physical groups with recomputed high-order kinematics.
   Numerical Q/PSD caches are promoted, not claimed to gain source precision. *)
$HistoryLength=0;$MaxExtraPrecision=10000;
source="C:/Users/HUAWEI/Documents/Codex/2026-07-26/jie/output/bfss";
base="D:/CodexRuns/bfss-level8-static";
out="D:/CodexRuns/bfss-static-original-repair-20261008";
precision=80;x=bfssRerunX2;tag="0p7336";
Get[FileNameJoin[{source,"BFSSGroundStateBootstrap.wl"}]];
kin=Get[FileNameJoin[{source,"thermal-kinematic-level8-system.wl"}]];
q=Import[FileNameJoin[{out,"q-level8-p80-recompiled.wxf"}],"WXF"];
gauss=Get[FileNameJoin[{source,"gauss-level8-noqward-checkpoint.wl"}]];
original=Get[FileNameJoin[{base,"bfss-adjoint-gap-level8-x2-"<>tag<>"-primal-exact-cache.wl"}]];
records=Values[Import[FileNameJoin[{out,"all-precise-kinematics-p80.wxf"}],"WXF"]];
If[Length[q]=!=207 || Length[records]<21,Print["INCOMPLETE_SOURCE_REPAIR"];Quit[2]];
isAffected[expr_]:=!FreeQ[expr,
 BFSSGroundStateBootstrap`Private`bfssMoment[w_List,k_]/;
 MemberQ[{{2,3},{2,4},{2,5},{4,1},{4,2}},{Count[w,"Psi"],Count[w,"X"|"P"]}]];
remaining=Select[kin["Expressions"],!isAffected[#]&];
oldAffected=Length[kin["Expressions"]]-Length[remaining];
residuals[eqs_]:=DeleteCases[Flatten[eqs/.Equal->Subtract],0|True];
replacement=residuals[Join[Lookup[records,"Cyclicity"],Lookup[records,"Hermiticity"]]]/.
 kin["XMoment"]->kin["XParameter"];
(* Remove only p80 arithmetic noise far below the independently tested
   permutation closure threshold, never historical 1e-7 coefficients. *)
replacement=Chop[replacement,10^-65];
newKin=Join[remaining,replacement];
vars=original["Variables"];nm=Length[kin["Variables"]];
rules=Join[Thread[kin["Variables"]->Take[vars,nm]+I Take[vars,-nm]],
 {kin["XMoment"]->x,kin["XParameter"]->x}];
all=DeleteDuplicates@Join[newKin,residuals[gauss["Equations"]],
 residuals[DeleteCases[DeleteDuplicates@Flatten[Values[q][[All,"Equations"]]],True]],
 residuals[{BFSSGroundStateBootstrap`BFSSZeroEnergyEquation[],
 BFSSGroundStateBootstrap`BFSSYukawaEquation[]}]];
(* Numeric tensor contractions can apply N to symbolic moment channel
   identifiers. Restore only identifiers that equal integers at source
   precision, before matching the original-coordinate substitution rules. *)
channelValues=Cases[all,HoldPattern[BFSSGroundStateBootstrap`Private`bfssMoment[w_List,k_Real]]:>k,Infinity];
If[Length[channelValues]>0 && Max[Abs[channelValues-Round[channelValues]]]>=10^-60,Print["NONINTEGER_CHANNEL_IDENTIFIER"];Quit[5]];
all=all/.HoldPattern[BFSSGroundStateBootstrap`Private`bfssMoment[w_List,k_Real]]:>BFSSGroundStateBootstrap`Private`bfssMoment[w,Round[k]];
all=all/.HoldPattern[h_[k_Real]]/;SymbolName[h]==="bfssX8PairingMoment" && Abs[k-Round[k]]<10^-60:>h[Round[k]];
all=all/.r_Real:>SetPrecision[r,precision];
mapped=all/.rules;
unresolved=DeleteDuplicates[Cases[mapped,HoldPattern[BFSSGroundStateBootstrap`Private`bfssMoment[__]],Infinity]];
If[Length[unresolved]>0,Print["UNMAPPED_ORIGINAL_MOMENTS ",Length[unresolved]," ",InputForm[Take[unresolved,UpTo[5]]]];Quit[6]];
real=ComplexExpand[Re[#]]&/@mapped;
imag=ComplexExpand[Im[#]]&/@mapped;
expressions=DeleteCases[Chop[Join[real,imag],10^-65],0];
ca=CoefficientArrays[expressions,vars];
If[Length[ca]=!=2,Print["NONAFFINE_REPAIR"];Quit[3]];
a=N[ca[[2]],precision];c=N[Normal[ca[[1]]],precision];


tpl=Get[base<>"/bfss-level8-x2-affine-exact-template.wl"];
psd=tpl["BasePSDExpressions"]/.tpl["TemplateParameter"]->x;
psd=psd/.Thread[tpl["Variables"]->vars];
psd=N[(#+Transpose[#])/2&/@psd,precision];
flat=Flatten[Flatten[Table[b[[i,j]],{i,Length[b]},{j,i}]]&/@psd];
pc=CoefficientArrays[flat,vars];
dest="D:/CodexRuns/bfss-largeN-finiteN-standard-20261009";
Export[dest<>"/level8-template.wxf",<|"EqualityMatrix"->a,"EqualityConstant"->c,"PSDGradient"->pc[[2]],"PSDCenter"->Normal[pc[[1]]],"Variables"->vars,"Dimensions"->(Length/@psd),"Parameter"->x,"Objective"->Join[{-1/2},ConstantArray[0,Length[vars]-1]],"ObjectiveConstant"->0,"Level"->8|>,"WXF"];
Print["LEVEL8_TEMPLATE_READY ",Dimensions[a]];
l7=Get[base<>"/bfss-static-unified-level7-x2-affine-template.wl"];
v7=l7["Variables"];ex7=l7["EqualityExpressions"]/.l7["TemplateParameter"]->x;
ec7=CoefficientArrays[ex7,v7];
b7=l7["BasePSDExpressions"]/.l7["TemplateParameter"]->x;b7=N[(#+Transpose[#])/2&/@b7,precision];
p7=CoefficientArrays[Flatten[Flatten[Table[b[[i,j]],{i,Length[b]},{j,i}]]&/@b7],v7];
oc7=CoefficientArrays[{l7["KObjective"]},v7];
Export[dest<>"/level7-template.wxf",<|"EqualityMatrix"->ec7[[2]],"EqualityConstant"->Normal[ec7[[1]]],"PSDGradient"->p7[[2]],"PSDCenter"->Normal[p7[[1]]],"Variables"->v7,"Dimensions"->(Length/@b7),"Parameter"->x,"Objective"->Normal[oc7[[2]]][[1]],"ObjectiveConstant"->First[Normal[oc7[[1]]]],"Level"->7|>,"WXF"];
Print["LEVEL7_TEMPLATE_READY ",Dimensions[ec7[[2]]]];
Quit[];
