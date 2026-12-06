#!/usr/bin/perl
# edit77.pl FILE MEM: the 12/03/2026 edit of example 77 (maintainer: "apply dD = 1 to example 77"):
# st.lpi.ineq.dD = 1 in place of 0 ((was) kept), the memory line of the new settings, header log.
# In place, CRLF kept, markers at column 77.
use strict; use warnings;
my ($file,$mem) = @ARGV;
open(my $fh,'<:raw',$file) or die "open $file: $!"; my @L = <$fh>; close $fh;
my $M = '% MMP, 12/03/2026';
sub mk { my ($code,$mark) = @_; my $s = length($code) < 76 ? sprintf('%-76s',$code) : "$code  "; return "$s$mark\r\n"; }
my ($hits,@out) = (0);
for my $l (@L) {
  (my $t = $l) =~ s/\r?\n$//;
  if ($t eq 'st.lpi.ineq.dD = 0;') { push @out, mk('% st.lpi.ineq.dD = 0;',"$M (was)"), mk('st.lpi.ineq.dD = 1;',$M); $hits++; next; }
  if ($t =~ /^% Estimated memory requirement: about \d+ GB\.\s+% MMP, 12\/02\/2026$/) { push @out, mk("% Estimated memory requirement: about $mem GB.",$M); $hits++; next; }
  push @out, $l;
  if ($t eq '% MMP, 12/02/2026: estimated memory requirement of the stated settings.') {
    push @out, map {"$_\r\n"} (
      "% MMP, 12/03/2026: slack lift degree dD = 1 in place of 0, with which",
      "%   the gain bound certifies with the bound fixed 1 % above its minimum;",
      "%   the memory estimate of these settings.");
    $hits++;
  }
}
die "expected 3 edits, made $hits" unless $hits == 3;
open($fh,'>:raw',$file) or die; print $fh @out; close $fh;
print "77: $hits edits in $file\n";
