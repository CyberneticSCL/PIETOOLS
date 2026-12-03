#!/usr/bin/perl
# edit6970.pl CASE FILE MEM DD: the 12/03/2026 edit of example 69 or 70 (maintainer: "apply the 69 and
# 70 mixed forms"): the PDE in the mixed position-strain form of 11/20 ('69mix2', '70mix'), the old
# lines kept as (was); DD 1 adds st.lpi.ineq.dD = 0; MEM the memory line (none if '-'); header log.
# In place, CRLF kept, markers at column 77.
use strict; use warnings;
my ($case,$file,$mem,$dd) = @ARGV;
open(my $fh,'<:raw',$file) or die "open $file: $!"; my @L = <$fh>; close $fh;
my $M = '% MMP, 12/03/2026';
sub mk { my ($code,$mark) = @_; my $s = length($code) < 76 ? sprintf('%-76s',$code) : "$code  "; return "$s$mark\r\n"; }
my (%A,@new,@cmt,@log);
if ($case eq '69') {
  %A = (b0 => qr/^u = pde_var\(\[s1;s2\],\[0,1;0,1\],\[2;2\]\);$/, b1 => qr/^\s+subs\(\[u;v;w\],s2,0\)==0;\s+subs\(\[u;v;w\],s2,1\)==0\];$/);
  @cmt = ("% Mixed position-strain form: the strain e1 = u_{s1} is a state and u",
          "% has no derivative in s1, so v_{t} = e1_{s1} + u_{s2s2}, e1_{t} = v_{s1},",
          "% and u_{s1}(t,0,s2) = -w_{s1}(t,0,s2) reads e1(t,0,s2) = -w_{s1}(t,0,s2).",
          "% u(t,1,s2) = 0 is not imposed: v(t,1,s2) = 0 holds u(t,1,s2) at its",
          "% initial value.");
  @new = ("u = pde_var([s1;s2],[0,1;0,1],[0;2]);",
          "e1 = pde_var([s1;s2],[0,1;0,1],[1;2]);",
          "v = pde_var([s1;s2],[0,1;0,1],[1;2]);",
          "w = pde_var([s1;s2],[0,1;0,1],[2;2]);",
          "PDE_t = [diff(u,'t')==v;",
          "         diff(v,'t')==diff(e1,s1)+diff(u,s2,2);",
          "         diff(e1,'t')==diff(v,s1);",
          "         diff(w,'t')==diff(w,s1,2)+diff(w,s2,2);",
          "         subs(u,s2,0)==0;           subs(u,s2,1)==0;",
          "         subs(e1,s1,0)==-subs(diff(w,s1),s1,0);",
          "         subs(e1,s2,0)==0;          subs(e1,s2,1)==0;",
          "         subs(v,s1,1)==0;           subs(v,s2,0)==0;     subs(v,s2,1)==0;",
          "         subs(w,s1,1)==0;           subs(w,s1,0)==subs(v,s1,0);",
          "         subs(w,s2,0)==0;           subs(w,s2,1)==0];");
  @log = ("% MMP, 12/03/2026: the PDE in a mixed position-strain form, with the",
          "%   strain e1 = u_{s1} as a state, in place of the form in u, v, w,",
          "%   which does not certify at these settings; every solution of the",
          "%   form in u, v, w, with e1 appended, solves the mixed form.");
} elsif ($case eq '70') {
  %A = (b0 => qr/^ph = pde_var\(\[s1;s2\],\[0,1;0,1\],\[2;2\]\);$/, b1 => qr/^\s+subs\(\[de;et\],s1,0\)==0;\s+subs\(\[de;et\],s1,1\)==0\];$/);
  @cmt = ("% Mixed position-strain form: the strain e2 = phi_{s2} is a state and",
          "% phi has no derivative in s2, so psi_{t} = phi_{s1s1} + e2_{s2},",
          "% e2_{t} = psi_{s2}, and phi_{s2}(t,s1,0) = -eta(t,s1) reads",
          "% e2(t,s1,0) = -eta(t,s1). phi(t,s1,1) = 0 is not imposed:",
          "% psi(t,s1,1) = 0 holds phi(t,s1,1) at its initial value.");
  @new = ("ph = pde_var([s1;s2],[0,1;0,1],[2;0]);",
          "e2 = pde_var([s1;s2],[0,1;0,1],[0;1]);",
          "ps = pde_var([s1;s2],[0,1;0,1],[2;1]);",
          "de = pde_var(s1,[0,1],2);",
          "et = pde_var(s1,[0,1],2);",
          "PDE_t = [diff(ph,'t')==ps;",
          "         diff(ps,'t')==diff(ph,s1,2)+diff(e2,s2);",
          "         diff(e2,'t')==diff(ps,s2);",
          "         diff(de,'t')==et;",
          "         diff(et,'t')==-et-de-subs(ps,s2,0);",
          "         subs([ph;ps],s1,0)==0;     subs([ph;ps],s1,1)==0;",
          "         subs(ps,s2,1)==0;",
          "         subs(e2,s2,0)==-et;",
          "         subs([de;et],s1,0)==0;     subs([de;et],s1,1)==0];");
  @log = ("% MMP, 12/03/2026: the PDE in a mixed position-strain form, with the",
          "%   strain e2 = phi_{s2} as a state, in place of the form in phi, psi,",
          "%   which does not certify at these settings; every solution of the",
          "%   form in phi, psi, with e2 appended, solves the mixed form.");
} else { die "case 69 or 70"; }
push @log, "%   Slack lift degree at its minimum (st.lpi.ineq.dD = 0)." if $dd;
push @log, "%   Estimated memory requirement added." if $mem ne '-';
my ($i0,$i1,$ist,$ilog) = (-1,-1,-1,-1);
for my $i (0..$#L) {
  (my $t = $L[$i]) =~ s/\r?\n$//;
  $i0 = $i if $t =~ $A{b0};
  $i1 = $i if $i0 >= 0 && $i1 < 0 && $t =~ $A{b1};
  $ist = $i if $t =~ /^st = lpisettings\('light'\);$/;
  $ilog = $i if $t =~ /^%   reference \(public release\); notes on tests and development removed\.$/;
}
die "anchors: $i0 $i1 $ist $ilog" if $i0 < 0 || $i1 < 0 || $ist < 0 || $ilog < 0 || $ilog > $i0 || $ist < $i1;
my @stl = ();
push @stl, mk("% Estimated memory requirement: about $mem GB.",$M) if $mem ne '-';
my @after = ();
push @after, mk('st.lpi.ineq.dD = 0;                     % slack lift degree at its minimum',$M) if $dd;
my @old = map { (my $s = $_) =~ s/\r?\n$//; mk("% $s","$M (was)") } @L[$i0..$i1];
my @add = (map { mk($_,$M) } @cmt, @new);
# bottom-up: st line, then the PDE block, then the header log
splice(@L,$ist+1,0,@after);
splice(@L,$ist,0,@stl);
splice(@L,$i0,$i1-$i0+1,@old,@add);
splice(@L,$ilog+1,0,map {"$_\r\n"} @log);
open($fh,'>:raw',$file) or die; print $fh @L; close $fh;
print "$case: edited $file (block ",$i0+1,"-",$i1+1,", st ",$ist+1,", dD $dd, mem $mem)\n";
