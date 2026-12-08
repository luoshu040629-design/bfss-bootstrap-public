Clear["Global`*"];

repoRoot=Nest[DirectoryName,DirectoryName[$InputFileName],3];
outDir=Environment["BFSS_MQM_OUTPUT"];
If[!StringQ[outDir],outDir=FileNameJoin[{repoRoot,"outputs","quartic-ground"}]];
If[!DirectoryQ[outDir],CreateDirectory[outDir,CreateIntermediateDirectories->True]];
csvPath=Environment["BFSS_MQM_GROUND_CSV"];
If[!StringQ[csvPath],csvPath=FileNameJoin[{outDir,"mqm_ground_complex_level6_d2_grid25_mosek_values.csv"}]];
rows = Rest@Import[csvPath];
numericRows = N[rows[[All, 1 ;; 6]]];

axisStyle = Directive[Black, Thick, 14];
tickStyle = Directive[Black, Bold, 13];
labelStyle[expr_] := Style[TraditionalForm[expr], Black, Bold, 19];
lowerStyle = Directive[RGBColor[0.08, 0.28, 0.90], Opacity[0.68]];
upperStyle = Directive[RGBColor[0.92, 0.12, 0.10], Opacity[0.48]];

surfacePlot[dataLower_, dataUpper_, zLabel_] := ListPlot3D[
  {dataLower, dataUpper},
  Mesh -> All,
  MeshStyle -> Directive[Black, Thin, Opacity[0.38]],
  PlotStyle -> {lowerStyle, upperStyle},
  Axes -> True,
  AxesStyle -> axisStyle,
  TicksStyle -> tickStyle,
  AxesLabel -> {labelStyle[t], labelStyle[\[Tau]], labelStyle[zLabel]},
  LabelStyle -> Directive[Black, Bold, 16],
  PlotRange -> All,
  BoxStyle -> Directive[Black, Thick],
  ViewPoint -> {1.7, -2.2, 1.35},
  ImagePadding -> {{80, 25}, {65, 25}},
  ImageSize -> 700];

realSurface = surfacePlot[
  numericRows[[All, {1, 2, 3}]],
  numericRows[[All, {1, 2, 4}]], Re[G]];
imagSurface = surfacePlot[
  numericRows[[All, {1, 2, 5}]],
  numericRows[[All, {1, 2, 6}]], Im[G]];

outputPath = FileNameJoin[{outDir,
    "mqm_ground_complex_level6_d2_grid25_mosek_surfaces_bold.png"}];
Export[outputPath,
  GraphicsRow[{realSurface, imagSurface}, Spacings -> 20,
    ImageSize -> 1480], ImageResolution -> 180];
Print[outputPath];
Quit[];
