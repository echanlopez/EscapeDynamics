(* MakeFigures.wl
   Figures of "Ionization channel of a Rydberg hydrogen atom near a topologically insulating surface",
   E. Chan-Lopez and A. Martin-Ruiz. Run with  wolframscript -file MakeFigures.wl
   The figures are exported to ../figures. License: MIT *)

here = DirectoryName[If[$InputFileName === "", NotebookFileName[], $InputFileName]];
data = FileNameJoin[{ParentDirectory[here], "data"}];
out = FileNameJoin[{ParentDirectory[here], "figures"}];
If[! DirectoryQ[out], CreateDirectory[out]];
load[f_] := Import[FileNameJoin[{data, f}], "CSV"];

{k06, k08} = {0.6000021300428405, 0.8};
{zc06, zc08} = {-0.7393036774500943, -0.7140090286704277};
axis[z_, k_] := 1/z + k/(z + 2) - k/(4 (z + 1));
(* regularized potential on u = 0, where the monopole term vanishes *)
w0[v_, xi_, k_] := v^2 (-xi + k/(2 - v^2/2) - k/(4 (1 - v^2/2)));
edge[v_?NumericQ, xi_, k_] := Sqrt[Max[0, 4 - 2 w0[v, xi, k]]];

sty = {FontFamily -> "Times", FontSize -> 11, FontColor -> Black};
ft[x_] := Style[x, Sequence @@ sty];
it[x_] := Style[x, Italic];
{xi0, ka, tt, at0} = {it["\[Xi]"], it["\[Kappa]"], OverTilde[it["t"]], OverTilde[it["\[Alpha]"]]};
{blue, red, dark} = {RGBColor[0.2, 0.35, 0.7], RGBColor[0.8, 0.3, 0.15], RGBColor[0.8, 0.1, 0.1]};
frame = {Frame -> True, Axes -> False, FrameStyle -> Directive[Black, sty], LabelStyle -> sty};
small = {AspectRatio -> 1, ImageSize -> {Automatic, 175}, ImagePadding -> {{44, 8}, {36, 20}}};
save[name_, g_] := Export[FileNameJoin[{out, name}], g];

(* figure 1: potential on the axis and threshold *)
kappa[a_] := (3*2 + a^2)/(5*2 + a^2);
saddle[k_] := z /. FindRoot[-1/z^2 - k/(z + 2)^2 + k/(4 (z + 1)^2) == 0, {z, -0.7, -0.99, -0.01}];
curve = Table[{a, axis[saddle[kappa[a]], kappa[a]]}, {a, 0., 2 Sqrt[10.], Sqrt[10.]/20}];
g1 = Legended[
   Show[Plot[{axis[z, k06], axis[z, k08]}, {z, -0.93, -0.36}, PlotStyle -> {{Black, AbsoluteThickness[1.3]}, {dark, AbsoluteThickness[1.3], AbsoluteDashing[{4, 3}]}}],
    Graphics[{AbsolutePointSize[5], Black, Point[{zc06, axis[zc06, k06]}], dark, Point[{zc08, axis[zc08, k08]}]}],
    PlotRange -> {{-0.95, -0.33}, {-2.6, -0.35}}, FrameLabel -> {ft[it["z"]], ft[Row[{it["U"], "(0, ", it["z"], ")"}]]}, PlotLabel -> ft["(a)"],
    FrameTicks -> {{{-2.5, -2, -1.5, -1, -0.5}, None}, {{-0.9, -0.7, -0.5}, None}}, Sequence @@ frame, Sequence @@ small],
   Placed[LineLegend[{Directive[Black, AbsoluteThickness[1.3]], Directive[dark, AbsoluteThickness[1.3], AbsoluteDashing[{4, 3}]]},
     {Row[{ka, " = 0.6"}], Row[{ka, " = 0.8"}]}, LabelStyle -> sty, LegendMarkerSize -> {16, 8}], {{0.97, 0.98}, {1, 1}}]];
g2 = Show[ListLinePlot[curve, PlotStyle -> {Black, AbsoluteThickness[1.3]}],
   Graphics[{AbsoluteThickness[0.6], GrayLevel[0.5], Line[{{0.12, -1.4517}, {1.25, -1.4475}}], Line[{{3.35, -1.4772}, {4.1, -1.4705}}],
     AbsolutePointSize[5], Black, Point[First[curve]], dark, Point[{Sqrt[10.], axis[zc08, k08]}],
     Text[ft[Row[{"TlBiSe", Subscript["", 2]}]], {1.4, -1.4465}, {-1, 0}],
     Text[Style[Subscript[at0, "c"], FontFamily -> "Times", FontSize -> 11, FontColor -> dark], {4.25, -1.469}, {-1, 0}]}],
   PlotRange -> {{-0.2, 6.5}, {-1.493, -1.442}}, FrameLabel -> {ft[at0], ft[Subscript[xi0, "c"]]}, PlotLabel -> ft["(b)"],
   FrameTicks -> {{{-1.49, -1.47, -1.45}, None}, {{0, 2, 4, 6}, None}}, Sequence @@ frame, Sequence @@ small];
save["fig1.pdf", Grid[{{g1, g2}}, Spacings -> {0.2, 0}]];

(* figures 2 and 4: escape-time maps; -1 outside the allowed region, -2 not ionized, 0 beyond the detection plane *)
map[m_, xi_, k_, {vm_, pm_}, {lo_, hi_}, range_, lines_, label_] := Show[
   Graphics[Raster[Map[Which[# == -1 || # == 0, {1, 1, 1}, # == -2, {0.81, 0.81, 0.81},
        True, List @@ ColorConvert[ColorData["SunsetColors"][Clip[(Log10[Max[#, 0.001]] - lo)/(hi - lo), {0, 1}]], "RGB"]] &, m, {2}], {{-vm, -pm}, {vm, pm}}]],
   Plot[{edge[v, xi, k], -edge[v, xi, k]}, {v, -Min[vm, 1.36], Min[vm, 1.36]}, PlotStyle -> Directive[Black, AbsoluteThickness[0.9]]],
   Graphics[{GrayLevel[0.3], AbsoluteThickness[0.8], AbsoluteDashing[{3, 2}], Line[{{#, -2.2}, {#, 2.2}}] & /@ lines}],
   FrameLabel -> {ft[it["v"]], ft[Subscript[it["p"], it["v"]]]}, PlotLabel -> ft[label], FrameTicks -> {{{-2, -1, 0, 1, 2}, None}, {{-1, 0, 1}, None}},
   PlotRange -> {range, {-2.2, 2.2}}, PlotRangeClipping -> True, AspectRatio -> 1.25, ImageSize -> {Automatic, 190}, ImagePadding -> {{34, 6}, {34, 20}}, Sequence @@ frame];
bar[{lo_, hi_}, ticks_] := BarLegend[{ColorData["SunsetColors"][(# - lo)/(hi - lo)] &, {lo, hi}}, LegendMarkerSize -> 130, LegendLabel -> ft[tt], Ticks -> ticks, LabelStyle -> sty];

cell = {1.414, 2.2} (1 + 1/299.);
r2 = {Log10[0.2], Log10[30.]}; sad = Sqrt[-2 zc06] {-1, 1};
save["fig2.pdf", Grid[{{
     map[load["map_xi-1_short.csv"], -1., k06, cell, r2, {-1.4, 1.4}, sad, Row[{"(a) ", xi0, " = \[Minus]1"}]],
     map[load["map_xi-0.5_short.csv"], -0.5, k06, cell, r2, {-1.4, 1.4}, sad, Row[{"(b) ", xi0, " = \[Minus]0.5"}]],
     bar[r2, Table[{Log10[x], x}, {x, {0.3, 1, 3, 10, 30}}]]}}, Spacings -> {0.2, 0}]];

long[f_, k_, zc_, label_] := With[{vm = Sqrt[-2 zc]}, map[load[f], -0.5, k, {vm, Max[Table[edge[v, -0.5, k], {v, 0, vm, vm/2000}]]}, {Log10[0.2], 4.2}, {-1.25, 1.25}, {}, label]];
save["fig4.pdf", Grid[{{long["map_k06_long.csv", k06, zc06, Row[{"(a) ", ka, " = 0.6"}]], long["map_k08_long.csv", k08, zc08, Row[{"(b) ", ka, " = 0.8"}]],
     bar[{Log10[0.2], 4.2}, Table[{n, Superscript[10, n]}, {n, 0, 4}]]}}, Spacings -> {0.2, 0}]];

(* figure 3: ionized fraction; columns kappa, xi, F(s <= 40), F(s <= 640) *)
fr = load["fraction_two_times.csv"];
sel[k_, c_] := Select[fr, Abs[First[#] - k] < 0.01 &][[All, {2, c}]];
{x06, x08} = {axis[zc06, k06], axis[zc08, k08]};
sl[k_, c_] := Row[{ka, " = ", k, ", ", it["s"], " \[LessEqual] ", c}];
marks = {{"\[EmptyCircle]", 8}, {"\[EmptySquare]", 8}};
lines = {Directive[blue, AbsoluteThickness[1.4]], Directive[red, AbsoluteThickness[1.4]]};
save["fig3.pdf", Legended[Show[
    ListLinePlot[{Prepend[sel[0.6, 3], {x06, 0}], Prepend[sel[0.8, 3], {x08, 0}]}, PlotStyle -> lines],
    ListPlot[{sel[0.6, 4], sel[0.8, 4]}, PlotMarkers -> marks, PlotStyle -> {blue, red}],
    Graphics[{AbsoluteDashing[{3, 3}], AbsoluteThickness[0.8], blue, Line[{{x06, 0}, {x06, 0.3}}], red, Line[{{x08, 0}, {x08, 0.3}}]}],
    PlotRange -> {{-1.52, -0.17}, {0, 1}}, FrameLabel -> {ft[xi0], ft[it["F"]]}, ImageSize -> 300, AspectRatio -> 0.72, Sequence @@ frame],
   Placed[Column[{LineLegend[lines, {sl[0.6, 40], sl[0.8, 40]}, LabelStyle -> sty, LegendMarkerSize -> {18, 9}],
      PointLegend[{blue, red}, {sl[0.6, 640], sl[0.8, 640]}, LegendMarkers -> marks, LabelStyle -> sty]}, Spacings -> 0], {{0.03, 0.98}, {0, 1}}]]];

(* figure 5: survival; columns t, then P for (kappa, xi) = (0.6, -1), (0.6, -0.5), (0.8, -0.5); -1 beyond the horizon *)
sv = load["survival_long.csv"];
ser[c_] := Select[sv[[All, {1, c}]], Last[#] >= 0 &];
st = {Directive[Black, AbsoluteThickness[1.4]], Directive[blue, AbsoluteThickness[1.4]], Directive[red, AbsoluteThickness[1.4], AbsoluteDashing[{5, 3}]]};
save["fig5.pdf", Legended[
   ListLogLinearPlot[{ser[2], ser[3], ser[4]}, Joined -> True, PlotStyle -> st, PlotRange -> {{0.08, 20000}, {0.3, 1.02}},
    FrameTicks -> {{Automatic, None}, {Table[{10.^n, Superscript[10, n]}, {n, -1, 4}], None}}, FrameLabel -> {ft[tt], ft[Row[{it["P"], "(", tt, ")"}]]},
    ImageSize -> 300, AspectRatio -> 0.72, Sequence @@ frame],
   Placed[LineLegend[st, {Row[{ka, " = 0.6, ", xi0, " = \[Minus]1"}], Row[{ka, " = 0.6, ", xi0, " = \[Minus]0.5"}], Row[{ka, " = 0.8, ", xi0, " = \[Minus]0.5"}]},
     LabelStyle -> sty, LegendMarkerSize -> {20, 10}], {{0.97, 0.97}, {1, 1}}]]];

out (* the folder of the figures *)
