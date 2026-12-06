#!/usr/bin/perl
# setdD.pl FILE OLD NEW MEM LOG...: replaces the line "st.lpi.ineq.dD = OLD;" (with or without a marker) by
# "% ... (was)" and "st.lpi.ineq.dD = NEW;", writes "% Estimated memory requirement: about MEM GB." before the line
# "st = lpisettings('light');" (replacing an existing memory line), and adds the LOG lines after the last header log
# line (the line before "% Determine the location of this example file"). Keeps the line endings of the file.
use strict; use warnings;
my ($file,$old,$new,$mem,@log) = @ARGV;
open(my $fh,'<:raw',$file) or die; my @L = <$fh>; close $fh;
my $eol = $L[0] =~ /\r\n$/ ? "\r\n" : "\n"; my $M = '% MMP, 12/03/2026';
sub mk { my ($c,$m) = @_; my $s = length($c) < 76 ? sprintf('%-76s',$c) : "$c  "; return "$s$m$eol"; }
my ($n,@o) = (0);
for my $i (0..$#L) {
  (my $t = $L[$i]) =~ s/\r?\n$//;
  if ($t =~ /^st\.lpi\.ineq\.dD = \Q$old\E;/) { push @o, mk("% st.lpi.ineq.dD = $old;","$M (was)"), mk("st.lpi.ineq.dD = $new;",$M); $n++; next; }
  if ($t =~ /^% Estimated memory requirement: about \d+ GB\./) { next; }
  if ($t =~ /^st = lpisettings\('light'\);/) { push @o, mk("% Estimated memory requirement: about $mem GB.",$M); $n++; }
  if ($t =~ /^% Determine the location of this example file/) {
    my $j = $#o; $j-- while $j >= 0 && $o[$j] =~ /^\s*\r?\n$/; splice(@o,$j+1,0,map {"$_$eol"} @log); $n++;
  }
  push @o, $L[$i];
}
die "expected 3 edits, made $n\n" unless $n == 3;
open($fh,'>:raw',$file) or die; print $fh @o; close $fh; print "edited $file\n";
