#!/usr/bin/perl
# edit41.pl FILE MEMTRUE MEMFALSE: the 12/03/2026 edit of example 41 (maintainer: "set =true,
# but put different settings in each path. For False, make a note that the resulting
# certificate may read as marginal but can be verified a posteriori. But memory estimates
# for both"), in place, CRLF kept, markers at column 77.
use strict; use warnings;
my ($file,$mt,$mf) = @ARGV;
open(my $fh,'<:raw',$file) or die "open $file: $!"; my @L = <$fh>; close $fh;
my $M = '% MMP, 12/03/2026';
sub mk { my ($code,$mark) = @_; my $s = length($code) < 76 ? sprintf('%-76s',$code) : "$code "; return "$s$mark\r\n"; }
my ($hits,@out) = (0);
for my $l (@L) {
  (my $t = $l) =~ s/\r?\n$//;
  if ($t eq 'expand_delays = false;') {
    push @out, mk('% expand_delays = false;',"$M (was)"), mk('expand_delays = true;',$M); $hits++; next;
  }
  if ($t =~ /^st = lpisettings\('light'\);/) {
    push @out, mk("% Estimated memory requirement: about $mt GB.",$M), $l,
      mk('if ~expand_delays',$M),
      mk("    % The delay kept as a delay: form 'P' with a reduced storage",$M),
      mk('    % (upper-integral s-length 0; theta-lengths [1;2;0] (multiplier;',$M),
      mk('    % upper; lower integral); at most one raise of the feasibility',$M),
      mk('    % passes). The test may report its result as unknown, a marginal',$M),
      mk('    % certificate that can be verified a posteriori: fix the storage',$M),
      mk('    % returned in info.aux and solve for the slack alone.',$M),
      mk("    % Estimated memory requirement: about $mf GB.",$M),
      mk("    evalin('base','stability_form = ''P'';');  % form of the stability test",$M),
      mk('    st.lpi.pos.len_com{1} = 0;',$M),
      mk('    st.lpi.pos.len_sos{1} = [1;2;0];',$M),
      mk('    st.sop.max_raise_feas = [1 1 0];',$M),
      mk('end',$M);
    $hits++; next;
  }
  push @out, $l;
  if ($t =~ /^% function \[PDE_t\] = PIETOOLS_PDE_Ex_Heat_Eq_w_Delayed_Boundary_Input\(GUI,params\)/) {
    push @out, map {"$_\r\n"} (
      "% MMP, 12/03/2026: expand_delays = true by default (the delay as the",
      "%   transport state x2 of the model above), with the settings of the",
      "%   form 'Q'; with expand_delays = false the stability test runs in the",
      "%   form 'P' with a reduced storage, whose result may read as unknown",
      "%   and can be verified a posteriori; estimated memory of both settings."); $hits++;
  }
}
die "expected 3 edits, made $hits" unless $hits == 3;
open($fh,'>:raw',$file) or die; print $fh @out; close $fh;
print "41: $hits edits in $file\n";
