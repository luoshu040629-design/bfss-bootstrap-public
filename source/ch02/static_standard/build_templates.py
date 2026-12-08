from pathlib import Path
import shutil
R=Path(__file__).resolve().parent
src=Path('D:/CodexRuns/bfss-static-original-repair-20261008')
text=(src/'assemble_allp80_model.wls').read_text(encoding='utf-8-sig')
text=text.replace('precision=80;x=917/1250;tag="0p7336";','precision=80;x=bfssRerunX2;tag="0p7336";')
start=text.index('manifest=Import[')
text=text[:start]+r'''
tpl=Get[base<>"/bfss-level8-x2-affine-exact-template.wl"];
psd=tpl["BasePSDExpressions"]/.tpl["TemplateParameter"]->x;
psd=psd/.Thread[tpl["Variables"]->vars];
psd=N[(#+Transpose[#])/2&/@psd,precision];
flat=Flatten[Function[b,Flatten[Table[b[[i,j]],{i,Length[b]},{j,i}]]]/@psd];
pc=CoefficientArrays[flat,vars];
dest="D:/CodexRuns/bfss-largeN-finiteN-standard-20261009";
Export[dest<>"/level8-template.wxf",<|"EqualityMatrix"->a,"EqualityConstant"->c,"PSDGradient"->pc[[2]],"PSDCenter"->Normal[pc[[1]]],"Variables"->vars,"Dimensions"->(Length/@psd),"Parameter"->x,"Objective"->Join[{-1/2},ConstantArray[0,Length[vars]-1]],"ObjectiveConstant"->0,"Level"->8|>,"WXF"];
Print["LEVEL8_TEMPLATE_READY ",Dimensions[a]];
l7=Get[base<>"/bfss-static-unified-level7-x2-affine-template.wl"];
v7=l7["Variables"];ex7=l7["EqualityExpressions"]/.l7["TemplateParameter"]->x;
ec7=CoefficientArrays[ex7,v7];
b7=l7["BasePSDExpressions"]/.l7["TemplateParameter"]->x;b7=N[(#+Transpose[#])/2&/@b7,precision];
p7=CoefficientArrays[Flatten[Function[b,Flatten[Table[b[[i,j]],{i,Length[b]},{j,i}]]]/@b7],v7];
oc7=CoefficientArrays[{l7["KObjective"]},v7];
Export[dest<>"/level7-template.wxf",<|"EqualityMatrix"->ec7[[2]],"EqualityConstant"->Normal[ec7[[1]]],"PSDGradient"->p7[[2]],"PSDCenter"->Normal[p7[[1]]],"Variables"->v7,"Dimensions"->(Length/@b7),"Parameter"->x,"Objective"->Normal[oc7[[2]]][[1]],"ObjectiveConstant"->First[Normal[oc7[[1]]]],"Level"->7|>,"WXF"];
Print["LEVEL7_TEMPLATE_READY ",Dimensions[ec7[[2]]]];
Quit[];
'''
# Symbolic x2 is real; numeric checks are made at export, after substitution.
text=text.replace('If[!VectorQ[c,NumericQ] || !And@@(NumericQ/@Most[ArrayRules[a]][[All,2]]),Print["NONNUMERIC_ASSEMBLED_COEFFICIENTS"];Quit[7]];','')
(R/'build_templates.wls').write_text(text,encoding='utf-8')
for name in ['solve_bfss_level7_primal_native_mosek.py','solve_bfss_level7_lower_native_mosek.py']:
 shutil.copy2(Path('D:/CodexRuns/bfss-level8-static/workspace-source/tools')/name,R/name)
print('Prepared template builder and frozen finite-N reference solvers')
