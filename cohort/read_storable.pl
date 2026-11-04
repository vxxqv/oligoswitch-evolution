use strict;
use warnings;
use Storable qw(retrieve);
use JSON::PP;

my ($input, $output) = @ARGV;
die "input and output required\n" unless defined $input && defined $output;
my $data = retrieve($input);
open my $handle, '>:encoding(UTF-8)', $output or die $!;
print {$handle} JSON::PP->new->canonical->encode($data);
close $handle or die $!;
print "Converted $input\n";
