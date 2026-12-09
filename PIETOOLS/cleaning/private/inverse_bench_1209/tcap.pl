#!/usr/bin/perl
# TCAP.PL SECONDS CMD ARGS... runs CMD in its own process group and kills
# the whole group (MATLAB and its children) after SECONDS. Exit 124 on timeout.
# DB, 12/09/2026: Initial coding.
my $t = shift;
my $pid = fork();
if ($pid == 0) { setpgrp(0,0); exec @ARGV; exit 127; }
local $SIG{ALRM} = sub { kill 'TERM', -$pid; sleep 20; kill 'KILL', -$pid; exit 124; };
alarm $t;
waitpid($pid,0);
alarm 0;
exit($? >> 8);
