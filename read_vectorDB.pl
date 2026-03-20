#!/home/chrisarg/perl5/perlbrew/perls/current/bin/perl
use v5.40;

use FindBin qw($Bin);
use lib $Bin;
use VectorIO qw(load_payload validate_vector_payload rebuild_vector_database);

use Getopt::Long;
use PDL;

sub usage {
    my ($msg) = @_;
    warn "$msg\n" if defined $msg;
    warn <<'USAGE';
Usage: $0 --in <input-file> [--preview <count>]

Options:
  --in,      -i   Input MessagePack file produced by simulate_vectorDB.pl
  --preview, -p   Number of vectors to preview by name (default: 5)
  --help,    -h   Show this help message
USAGE
    exit($msg ? 1 : 0);
}

my $in = 'vector_db.msgpack';
my $preview = 5;
my $help;

GetOptions(
    'in|i=s'      => \$in,
    'preview|p=i' => \$preview,
    'help|h'      => \$help,
) or usage('Invalid options');

usage() if $help;
usage('--preview must be a non-negative integer') if $preview < 0;
usage("Input file '$in' does not exist") if !-f $in;

my $payload = load_payload($in);
validate_vector_payload($payload);
my $database = rebuild_vector_database($payload);

my $meta = $database->{meta};
my $preview_count = $preview;
$preview_count = @{ $database->{names} } if $preview_count > @{ $database->{names} };

print "Loaded vector database from $in\n";
print "  dimension: $meta->{vector_dim}\n";
print "  count:     $meta->{vector_count}\n";
print "  format:    $meta->{format}\n" if defined $meta->{format};
print "  pdl dims:  " . join('x', $database->{vectors}->dims) . "\n";

if ($preview_count > 0) {
    my $rows = $database->{vectors}->unpdl;
    print "  preview:\n";

    for my $index (0 .. $preview_count - 1) {
        my $name = $database->{names}[$index];
        my $values = join(', ', map { sprintf('%.6f', $_) } @{ $rows->[$index] });
        print "    $name => [$values]\n";
    }
}