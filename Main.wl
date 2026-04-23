<< xAct`xTensor`

(*Basic definitions*)
DefManifold[M10, 
  10, {\[Alpha], \[Beta], \[Gamma], \[Delta], \[Mu], \[Mu]1, \[Mu]2, \
\[Mu]3, \[Mu]4, \[Nu], \[Nu]1, \[Nu]2, \[Nu]3, \[Nu]4, \[Rho], \
\[Sigma], \[Tau], \[Theta], \[Rho]1, \[Rho]2, \[Rho]3, \[Rho]4, \
\[Rho]5, \[Kappa]1, \[Kappa]2, \[Kappa]3, \[Kappa]4, \[Kappa]5, \
\[Lambda], a1, a2, a3}];

DefMetric[-1, g[-\[Mu], -\[Nu]], CD];

DefTensor[Lambda[-\[Alpha], -\[Beta], -\[Gamma], -\[Delta], -\[Mu]], 
  M10, Antisymmetric[{-\[Alpha], -\[Beta], -\[Gamma], -\[Delta], \
-\[Mu]}], PrintAs -> "\[CapitalLambda]"];

ruleSelfDual = 
  Lambda[-\[Mu]1_, -\[Mu]2_, -\[Mu]3_, -\[Mu]4_, -\[Mu]5_] :> (1/
      120) epsilon[-\[Mu]1, -\[Mu]2, -\[Mu]3, -\[Mu]4, -\[Mu]5, \
\[Nu]1, \[Nu]2, \[Nu]3, \[Nu]4, \[Nu]5]*
    Lambda[-\[Nu]1, -\[Nu]2, -\[Nu]3, -\[Nu]4, -\[Nu]5];

DefTensor[M[-\[Alpha], -\[Beta]], M10, Symmetric[{-\[Alpha], -\[Beta]}]];

DefTensor[
  Nten[-\[Alpha], -\[Beta], -\[Gamma], -\[Mu], -\[Nu], -\[Rho]], 
  M10, {Antisymmetric[{1, 2, 3}], Antisymmetric[{4, 5, 6}]}, 
  PrintAs -> "N"];

ruleTraceN = 
  Nten[\[Mu]1_, \[Mu]2_, \[Mu]3_, \[Nu]1_, \[Nu]2_, \[Nu]3_] /; 
    AnyTrue[Permutations[{\[Mu]1, \[Mu]2, \[Mu]3, \[Nu]1, \[Nu]2, \
\[Nu]3}], (#[[3]] + #[[6]] == 0) &] :> (1/
      8) (delta[\[Nu]1, \[Mu]1] M[\[Nu]2, \[Mu]2] - 
      delta[\[Nu]2, \[Mu]1] M[\[Nu]1, \[Mu]2] - 
      delta[\[Nu]1, \[Mu]2] M[\[Nu]2, \[Mu]1] + 
      delta[\[Nu]2, \[Mu]2] M[\[Nu]1, \[Mu]1]);

ruleTrM = {M[\[Mu]_, -\[Mu]_] :> 0, M[-\[Mu]_, \[Mu]_] :> 0};

DefTensor[I4[], M10];
DefTensor[I81[], M10];
DefTensor[I12[], M10];

(*I4:2-cycle*)
ruleI4 = M[\[Mu]1_, \[Nu]1_] M[\[Mu]2_, \[Nu]2_] /; 
    AnyTrue[Permutations[{\[Mu]1, \[Nu]1, \[Mu]2, \[Nu]2}], (#[[
           1]] + #[[2]] == 0 && #[[3]] + #[[4]] == 0) &] :> I41[];

(*I8:4-cycle*)
ruleI8 = 
  M[\[Mu]1_, \[Nu]1_] M[\[Mu]2_, \[Nu]2_]  M[\[Mu]3_, \[Nu]3_]  M[\
\[Mu]4_, \[Nu]4_] /; 
    AnyTrue[Permutations[{\[Mu]1, \[Nu]1, \[Mu]2, \[Nu]2, \[Mu]3, \
\[Nu]3, \[Mu]4, \[Nu]4}], (#[[1]] + #[[8]] == 0 && #[[2]] + #[[3]] == 
         0 && #[[4]] + #[[5]] == 0 && #[[6]] + #[[7]] == 0) &] :> I81[];

(*I12:6-cycle*)
ruleI12 = 
  M[\[Mu]1_, \[Nu]1_]  M[\[Mu]2_, \[Nu]2_]  M[\[Mu]3_, \[Nu]3_] M[\
\[Mu]4_, \[Nu]4_] M[\[Mu]5_, \[Nu]5_]  M[\[Mu]6_, \[Nu]6_] /; 
    AnyTrue[Permutations[{\[Mu]1, \[Nu]1, \[Mu]2, \[Nu]2, \[Mu]3, \
\[Nu]3, \[Mu]4, \[Nu]4, \[Mu]5, \[Nu]5, \[Mu]6, \[Nu]6}], (#[[
           1]] + #[[12]] == 0 && #[[2]] + #[[3]] == 
         0 && #[[4]] + #[[5]] == 0 && #[[6]] + #[[7]] == 
         0 && #[[8]] + #[[9]] == 0 && #[[10]] + #[[11]] == 0) &] :> 
   I121[];

(*irreducible SO(1,9) irrep*)
DefTensor[N1050[-\[Mu]1, -\[Mu]2, -\[Mu]3, -\[Nu]1, -\[Nu]2, -\[Nu]3],
   M10, {Antisymmetric[{1, 2, 3}], Antisymmetric[{4, 5, 6}]}, 
  PrintAs -> "N^{(1050)}"];

DefTensor[N4125[-\[Mu]1, -\[Mu]2, -\[Mu]3, -\[Nu]1, -\[Nu]2, -\[Nu]3],
   M10, {Antisymmetric[{1, 2, 3}], Antisymmetric[{4, 5, 6}]}, 
  PrintAs -> "N^{(4125)}"];

ruleNten = 
  Nten[\[Mu]1_, \[Mu]2_, \[Mu]3_, \[Nu]1_, \[Nu]2_, \[Nu]3_] :> 
   5 N1050[\[Mu]1, \[Mu]2, \[Mu]3, \[Nu]1, \[Nu]2, \[Nu]3] + 
    N4125[\[Mu]1, \[Mu]2, \[Mu]3, \[Nu]1, \[Nu]2, \[Nu]3] + (9/
       28) Antisymmetrize[
      Antisymmetrize[
       delta[\[Mu]1, -a1] delta[\[Mu]2, -a2] M[\[Mu]3, -a3] g[
         a1, \[Nu]1] g[a2, \[Nu]2] g[
         a3, \[Nu]3], {\[Mu]1, \[Mu]2, \[Mu]3}], {\[Nu]1, \[Nu]2, \
\[Nu]3}];
