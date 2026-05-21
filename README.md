# Learn the Basics
This Wolfram code has been written in order to fully compute the 5th order solution of the root-$T\bar{T}$ flow equation, which has been solved up to the third order in my [Master Thesis](https://github.com/SmoothManifold99/Master_Thesis). Basically the two main objects that we should work out are $U_{12}$ and $T'_{8}$.

# Explaining the rules
The main goal of this program is the implementation of the following identities that hold for rank-5 antisymmetric tensors in 10d
```
ruleTraceN = 
  Nten[\[Mu]1_, \[Mu]2_, \[Mu]3_, \[Nu]1_, \[Nu]2_, \[Nu]3_] /; 
    AnyTrue[Permutations[{\[Mu]1, \[Mu]2, \[Mu]3, \[Nu]1, \[Nu]2, \
\[Nu]3}], (#[[3]] + #[[6]] == 0) &] :> (1/
      8) (delta[\[Nu]1, \[Mu]1] M[\[Nu]2, \[Mu]2] - 
      delta[\[Nu]2, \[Mu]1] M[\[Nu]1, \[Mu]2] - 
      delta[\[Nu]1, \[Mu]2] M[\[Nu]2, \[Mu]1] + 
      delta[\[Nu]2, \[Mu]2] M[\[Nu]1, \[Mu]1]);
```
and 
```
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
```
Unfortunately there seems to be a problem whithin these definitions. I have uploaded a SE question in [this link](https://mathematica.stackexchange.com/q/319171/116563). Any suggestion would be appreciated.
