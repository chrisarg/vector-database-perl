#!/home/chrisarg/perl5/perlbrew/perls/current/bin/perl
use v5.40;

use FindBin qw($Bin);
use lib $Bin;
use VectorIO qw(
    load_payload
    validate_vector_payload
    validate_kmeans_payload
    rebuild_vector_database
    unpack_inverted_lists
);

use Getopt::Long;
use Time::HiRes qw(gettimeofday tv_interval);
use PDL;

sub usage {
    my ($msg) = @_;
    warn "$msg\n" if defined $msg;
    warn <<'USAGE';
Usage: $0 --queries <query-file> --database <database-file> --centroids <centroid-file> [--nprobe <count>] [--topk <count>] [--values <count>]

Options:
  --queries,   -q   Input query vector database produced by simulate_vectorDB.pl
  --database,  -d   Full vector database produced by simulate_vectorDB.pl
  --centroids, -c   Kmeans centroid database produced by kmeans.pl
  --nprobe,    -n   Number of nearest centroid lists to probe during IVF search (default: 1)
  --topk,      -k   Number of nearest neighbors to return per query (default: 1)
    --values,    -v   Number of vector elements to print per query/match (default: all)
  --help,      -h   Show this help message
USAGE
    exit($msg ? 1 : 0);
}

sub top_k_neighbors ($matrix, $query_column, $topk) {
    my $distances = (($matrix - $query_column) ** 2)->sumover;
    my @sorted_indices = qsorti($distances)->list;
    my $limit = $topk < @sorted_indices ? $topk : scalar @sorted_indices;
    my @best_indices = @sorted_indices[0 .. $limit - 1];
    my @best_distances = map { 0.0 + $distances->at($_) } @best_indices;

    return (\@best_indices, \@best_distances);
}

sub collect_ivf_candidates ($query_column, $database, $centroids, $inverted_lists, $nprobe) {
    my ($centroid_indices) = top_k_neighbors($centroids->{vectors}, $query_column, $nprobe);

    my @candidate_indices;
    my %seen;
    for my $centroid_index (@$centroid_indices) {
        for my $candidate_index (@{ $inverted_lists->[$centroid_index] }) {
            next if $seen{$candidate_index}++;
            push @candidate_indices, $candidate_index;
        }
    }

    if (!@candidate_indices) {
        @candidate_indices = 0 .. $database->{meta}{vector_count} - 1;
    }

    return \@candidate_indices;
}

sub run_full_search ($queries, $database, $topk) {
    my @all_indices;
    my @all_distances;
    my $start = [gettimeofday];

    for my $query_index (0 .. $queries->{meta}{vector_count} - 1) {
        my $query_column = $queries->{vectors}->dice_axis(1, pdl([$query_index]));
        my ($best_indices, $best_distances) = top_k_neighbors($database->{vectors}, $query_column, $topk);
        push @all_indices, $best_indices;
        push @all_distances, $best_distances;
    }

    my $seconds = tv_interval($start, [gettimeofday]);
    return {
        seconds   => $seconds,
        indices   => \@all_indices,
        distances => \@all_distances,
    };
}

sub run_ivf_search ($queries, $database, $centroids, $inverted_lists, $nprobe, $topk) {
    my @all_indices;
    my @all_distances;
    my @candidate_counts;
    my $start = [gettimeofday];

    for my $query_index (0 .. $queries->{meta}{vector_count} - 1) {
        my $query_column = $queries->{vectors}->dice_axis(1, pdl([$query_index]));
        my $candidate_indices = collect_ivf_candidates($query_column, $database, $centroids, $inverted_lists, $nprobe);

        my $candidate_matrix = $database->{vectors}->dice_axis(1, pdl($candidate_indices)->long);
        my ($local_indices, $best_distances) = top_k_neighbors($candidate_matrix, $query_column, $topk);
        my @best_indices = map { $candidate_indices->[$_] } @$local_indices;

        push @all_indices, \@best_indices;
        push @all_distances, $best_distances;
        push @candidate_counts, scalar @$candidate_indices;
    }

    my $seconds = tv_interval($start, [gettimeofday]);
    return {
        seconds          => $seconds,
        indices          => \@all_indices,
        distances        => \@all_distances,
        candidate_counts => \@candidate_counts,
    };
}

sub evaluate_against_full ($full_result, $approx_result, $query_count, $topk) {
    my $top1_matches = 0;
    my $exact_topk_matches = 0;
    my $topk_overlap = 0;

    for my $index (0 .. $query_count - 1) {
        my $full_indices = $full_result->{indices}[$index];
        my $approx_indices = $approx_result->{indices}[$index];
        my %full_lookup = map { $_ => 1 } @$full_indices;
        my $overlap = 0;

        $top1_matches++ if $full_indices->[0] == $approx_indices->[0];
        for my $candidate (@$approx_indices) {
            $overlap++ if $full_lookup{$candidate};
        }

        $topk_overlap += $overlap / $topk;
        $exact_topk_matches++ if join(',', @$full_indices) eq join(',', @$approx_indices);
    }

    return {
        top1_agreement  => $top1_matches / $query_count,
        topk_recall     => $topk_overlap / $query_count,
        exact_topk_match => $exact_topk_matches / $query_count,
    };
}

sub format_vector ($values, $value_limit) {
    my $count = scalar @$values;
    my $limit = !defined($value_limit) || $value_limit >= $count ? $count : $value_limit;
    my @display = @$values[0 .. $limit - 1];
    my $suffix = $limit < $count ? ', ...' : '';

    return '[' . join(', ', map { sprintf('%.6f', $_) } @display) . $suffix . ']';
}

sub print_query_match_details ($queries, $database, $full_result, $ivf_result, $value_limit) {
    my $query_rows = $queries->{vectors}->unpdl;
    my $database_rows = $database->{vectors}->unpdl;

    say "\nPer-query top1 matches";

    for my $query_index (0 .. $queries->{meta}{vector_count} - 1) {
        my $full_index = $full_result->{indices}[$query_index][0];
        my $ivf_index = $ivf_result->{indices}[$query_index][0];

        say "  query $queries->{names}[$query_index] => " . format_vector($query_rows->[$query_index], $value_limit);
        say "    full:   $database->{names}[$full_index] dist="
            . sprintf('%.6f', $full_result->{distances}[$query_index][0])
            . ' vec=' . format_vector($database_rows->[$full_index], $value_limit);
        say "    ivf:    $database->{names}[$ivf_index] dist="
            . sprintf('%.6f', $ivf_result->{distances}[$query_index][0])
            . ' vec=' . format_vector($database_rows->[$ivf_index], $value_limit);
    }
}

sub summarize_results ($queries, $database, $full_result, $ivf_result, $ivf_metrics, $topk, $nprobe, $value_limit) {
    my $query_count = $queries->{meta}{vector_count};
    my $database_count = $database->{meta}{vector_count};

    my $candidate_counts = pdl($ivf_result->{candidate_counts})->double;
    my $average_candidates = 0.0 + $candidate_counts->avg;
    my $candidate_fraction = $average_candidates / $database_count;
    my $ivf_speedup = $ivf_result->{seconds} > 0
        ? $full_result->{seconds} / $ivf_result->{seconds}
        : 0;

    say "Compared full search and IVF\n";
    say "  queries:              $query_count";
    say "  database items:       $database_count";
    say "  vector dimension:     $database->{meta}{vector_dim}";
    say "  centroid count:       $ivf_result->{centroid_count}";
    say "  nprobe:               $nprobe";
    say "  topk:                 $topk";
    say "  full search seconds:  " . sprintf('%.6f', $full_result->{seconds});
    say "  ivf search seconds:   " . sprintf('%.6f', $ivf_result->{seconds});
    say "  ivf speedup:          " . sprintf('%.3f', $ivf_speedup) . "x";
    say "  avg candidates/query: " . sprintf('%.2f', $average_candidates);
    say "  candidate fraction:   " . sprintf('%.6f', $candidate_fraction);
    say "  full vs ivf top1 agreement:    " . sprintf('%.6f', $ivf_metrics->{top1_agreement});
    say "  full vs ivf topk recall:       " . sprintf('%.6f', $ivf_metrics->{topk_recall});
    say "  full vs ivf exact topk match:  " . sprintf('%.6f', $ivf_metrics->{exact_topk_match});

    print_query_match_details($queries, $database, $full_result, $ivf_result, $value_limit);
}

my $query_path;
my $database_path;
my $centroid_path;
my $nprobe = 1;
my $topk = 1;
my $value_limit;
my $help;

GetOptions(
    'queries|q=s'   => \$query_path,
    'database|d=s'  => \$database_path,
    'centroids|c=s' => \$centroid_path,
    'nprobe|n=i'    => \$nprobe,
    'topk|k=i'      => \$topk,
    'values|v=i'    => \$value_limit,
    'help|h'        => \$help,
) or usage('Invalid options');

usage() if $help;
usage('Missing required option --queries') if !defined($query_path);
usage('Missing required option --database') if !defined($database_path);
usage('Missing required option --centroids') if !defined($centroid_path);
usage('--nprobe must be a positive integer') if $nprobe <= 0;
usage('--topk must be a positive integer') if $topk <= 0;
usage('--values must be a positive integer') if defined($value_limit) && $value_limit <= 0;
usage("Input file '$query_path' does not exist") if !-f $query_path;
usage("Input file '$database_path' does not exist") if !-f $database_path;
usage("Input file '$centroid_path' does not exist") if !-f $centroid_path;

my $query_payload = load_payload($query_path);
my $database_payload = load_payload($database_path);
my $centroid_payload = load_payload($centroid_path);

validate_vector_payload($query_payload);
validate_vector_payload($database_payload);
validate_kmeans_payload(
    $centroid_payload,
    $database_payload->{meta}{vector_count},
    $database_payload->{meta}{vector_dim},
);

die "Query and database vector dimensions do not match\n"
    if $query_payload->{meta}{vector_dim} != $database_payload->{meta}{vector_dim};

usage('--nprobe cannot exceed the number of centroids')
    if $nprobe > $centroid_payload->{meta}{vector_count};

usage('--topk cannot exceed the number of database items')
    if $topk > $database_payload->{meta}{vector_count};

my $queries = rebuild_vector_database($query_payload);
my $database = rebuild_vector_database($database_payload);
my $centroids = rebuild_vector_database($centroid_payload);
my $inverted_lists = unpack_inverted_lists($centroid_payload);

my $full_result = run_full_search($queries, $database, $topk);
my $ivf_result = run_ivf_search($queries, $database, $centroids, $inverted_lists, $nprobe, $topk);
$ivf_result->{centroid_count} = $centroid_payload->{meta}{vector_count};
my $ivf_metrics = evaluate_against_full($full_result, $ivf_result, $queries->{meta}{vector_count}, $topk);

summarize_results($queries, $database, $full_result, $ivf_result, $ivf_metrics, $topk, $nprobe, $value_limit);