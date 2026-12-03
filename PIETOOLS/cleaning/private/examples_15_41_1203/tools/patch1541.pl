#!/usr/bin/perl
# patch1541.pl CASE FILE: the edits of 12/03/2026 to example 15 or 41, in place,
# CRLF kept; each changed line carries the marker at column 77.
use strict; use warnings;
my ($case,$file) = @ARGV;
open(my $fh,'<:raw',$file) or die "open $file: $!"; my @L = <$fh>; close $fh;
my $M = '% MMP, 12/03/2026';
sub mk { my ($code,$mark) = @_; my $s = length($code) < 76 ? sprintf('%-76s',$code) : "$code "; return "$s$mark\r\n"; }
my ($hits,@out) = (0);
for my $l (@L) {
  (my $t = $l) =~ s/\r?\n$//;
  if ($case eq '15') {
    if ($t eq "evalin('base','stability_dual= 1;');") {
      push @out, mk("% evalin('base','stability_dual= 1;');","$M (was)"), mk("evalin('base','stability = 1;');",$M); $hits++; next;
    }
    push @out, $l;
    if ($t =~ /^st\.lpi\.ineq\.dD = 0;/) {
      push @out, mk("st.sop.deg_Q{1} = [0 1 1];  % Q: constant multiplier, kernels of degree 1",$M); $hits++;
    }
    if ($t =~ /^% function \[PDE_t,PDE_b\] = PIETOOLS_PDE_Ex_Timoshenko_Beam_2\(GUI,params\)/) {
      push @out, map {"$_\r\n"} (
        "% MMP, 12/03/2026: the primal stability test (stability = 1, form 'Q'),",
        "%   with Q of degree [0 1 1] (a constant multiplier and integral kernels",
        "%   of degree 1), in place of the dual test, which does not certify at",
        "%   these settings; st in the entry of 11/21/2026 is now the setting of",
        "%   the primal test."); $hits++;
    }
  } elsif ($case eq '41') {
    if ($t =~ /^evalin\('base','stability_form = ''Q'';'\);  % form of the stability test\s+% MMP, 11\/21\/2026$/) {
      push @out, mk("% evalin('base','stability_form = ''Q'';');  % form of the stability test","$M (was)"),
                 mk("evalin('base','stability_form = ''P'';');  % form of the stability test",$M); $hits++; next;
    }
    push @out, $l;
    if ($t =~ /^st = lpisettings\('light'\);/) {
      push @out, mk("% (upper-integral s-length 0; theta-lengths [1;2;0] (multiplier;",$M),
                 mk("% upper; lower integral); at most one raise of the feasibility",$M),
                 mk("% passes)",$M),
                 mk("st.lpi.pos.len_com{1} = 0;",$M),
                 mk("st.lpi.pos.len_sos{1} = [1;2;0];",$M),
                 mk("st.sop.max_raise_feas = [1 1 0];",$M); $hits++;
    }
    if ($t =~ /^% function \[PDE_t\] = PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input\(GUI,params\)/) {
      push @out, map {"$_\r\n"} (
        "% MMP, 12/03/2026: stability tested in the form 'P' with a reduced",
        "%   storage (upper-integral s-length 0, theta-lengths [1;2;0], at most",
        "%   one raise of the feasibility passes), in place of the form 'Q', which",
        "%   does not certify at these settings; stability_form = 'Q' in the",
        "%   entry of 11/21/2026 is now 'P'."); $hits++;
    }
  } else { die "case 15 or 41"; }
}
die "expected 3 edits, made $hits" unless $hits == 3;
open($fh,'>:raw',$file) or die; print $fh @out; close $fh;
print "$case: $hits edits in $file\n";
