#!/usr/bin/perl
# edit50.pl FILE: the 12/03/2026 edit of example 50 (maintainer: "I suppose we can remove the dual
# for 50"): H2_norm_dual = 1 commented out as (was), header log entry. In place, CRLF kept.
use strict; use warnings;
my ($file) = @ARGV;
open(my $fh,'<:raw',$file) or die "open $file: $!"; my @L = <$fh>; close $fh;
my $M = '% MMP, 12/03/2026';
sub mk { my ($code,$mark) = @_; my $s = length($code) < 76 ? sprintf('%-76s',$code) : "$code  "; return "$s$mark\r\n"; }
my ($hits,@out) = (0);
for my $l (@L) {
  (my $t = $l) =~ s/\r?\n$//;
  if ($t eq "evalin('base','H2_norm_dual = 1;');") { push @out, mk("% evalin('base','H2_norm_dual = 1;');","$M (was)"); $hits++; next; }
  push @out, $l;
  if ($t eq '%   reference (public release); notes on tests and development removed.') {
    push @out, map {"$_\r\n"} (
      "% MMP, 12/03/2026: the dual H2 norm test removed: it contains the dual",
      "%   stability condition, which fails for this system in two variables,",
      "%   so it is infeasible at every setting tried.");
    $hits++;
  }
}
die "expected 2 edits, made $hits" unless $hits == 2;
open($fh,'>:raw',$file) or die; print $fh @out; close $fh;
print "50: $hits edits in $file\n";
