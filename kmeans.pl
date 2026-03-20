#!/home/chrisarg/perl5/perlbrew/perls/current/bin/perl
use v5.40;

use FindBin qw($Bin);
use lib $Bin;
use VectorIO qw(
  pack_vector_rows
  load_payload
  write_payload
  validate_vector_payload
  rebuild_vector_database
);

use File::Spec;
use Getopt::Long;
use Time::HiRes qw(gettimeofday tv_interval);
use PDL;
use PDL::Stats::Kmeans;

set_autopthread_targ(4);
set_autopthread_size(.000);

sub usage {
    my ($msg) = @_;
    warn "$msg\n" if defined $msg;
    warn <<'USAGE';
Usage: $0 --database <input-file> [--centroids <count>]

Options:
  --database,  -d   Input MessagePack vector database produced by simulate_vectorDB.pl
  --centroids, -c   Number of centroids to build (default: floor(sqrt(item_count)))
  --minibatch, -m   Use mini-batch kmeans with default batch size min(256, item_count)
  --batch-size, -b  Mini-batch size override; implies --minibatch
  --iterations, -i  Maximum mini-batch update iterations (default: 200)
  --tolerance, -t   Mini-batch normalized drift tolerance (default: 1e-3)
  --mb-trace        Print mini-batch iteration number and normalized convergence value
  --help,      -h   Show this help message
USAGE
    exit( $msg ? 1 : 0 );
}

sub build_centroid_names ($count) {
    return [ map { sprintf( 'centroid%07d', $_ + 1 ) } 0 .. $count - 1 ];
}

sub build_inverted_index ($assignments) {
    my $ind         = $assignments->qsorti;
    my $sorted_vals = $assignments->index($ind);
    my $changes = $sorted_vals->slice("1:-1") != $sorted_vals->slice("0:-2");
    my $offsets = append( pdl( long, [0] ), which($changes) + 1 );
    my $present_centroids = $sorted_vals->index($offsets);

    return ( $offsets, $ind, $present_centroids );
}

sub derive_output_path ($input_path) {
    my ( $volume, $directories, $filename ) =
      File::Spec->splitpath($input_path);
    $filename =~ s/\.[^.]+$//;
    return File::Spec->catpath( $volume, $directories,
        $filename . '.kmeans.msgpack' );
}

sub initialize_kmeanspp_centroids ( $data, $centroid_count ) {
  my $rows = $data->transpose->unpdl;
  my $observation_count = scalar @$rows;
  my $target_count = $centroid_count < $observation_count
    ? $centroid_count
    : $observation_count;
  my $vector_dim = scalar @{ $rows->[0] };
  my @selected = ( int( rand($observation_count) ) );
  my %selected = ( $selected[0] => 1 );
  my @min_dist_sq;

  while ( @selected < $target_count ) {
    my $last_center = $rows->[ $selected[-1] ];
    my $total = 0.0;

    for my $row_index ( 0 .. $observation_count - 1 ) {
      if ( $selected{$row_index} ) {
        $min_dist_sq[$row_index] = 0.0;
        next;
      }

      my $dist_sq = 0.0;
      for my $dim_index ( 0 .. $vector_dim - 1 ) {
        my $delta =
          $rows->[$row_index][$dim_index] - $last_center->[$dim_index];
        $dist_sq += $delta * $delta;
      }

      if ( !defined $min_dist_sq[$row_index]
        || $dist_sq < $min_dist_sq[$row_index] ) {
        $min_dist_sq[$row_index] = $dist_sq;
      }
      $total += $min_dist_sq[$row_index];
    }

    my $next_index;
    if ( $total <= 0 ) {
      my @candidates = grep { !$selected{$_} } 0 .. $observation_count - 1;
      $next_index = $candidates[ int( rand(@candidates) ) ];
    }
    else {
      my $threshold = rand($total);
      my $cumulative = 0.0;
      for my $row_index ( 0 .. $observation_count - 1 ) {
        next if $selected{$row_index};
        $cumulative += $min_dist_sq[$row_index];
        if ( $cumulative >= $threshold ) {
          $next_index = $row_index;
          last;
        }
      }

      if ( !defined $next_index ) {
        ($next_index) = grep { !$selected{$_} }
          reverse 0 .. $observation_count - 1;
      }
    }

    push @selected, $next_index;
    $selected{$next_index} = 1;
  }

  return pdl( [ map { [ @{ $rows->[$_] } ] } @selected ] )->transpose->float;
}

sub repair_empty_centroids ( $data, $centroids, $trace = 0 ) {
    my $observation_count = $data->dim(0);
    my $cluster_count = $centroids->dim(0);
    my $cluster = $data->assign($centroids);
    my $cluster_sizes = $cluster->sumover;
    my @empty_clusters = list which( $cluster_sizes == 0 );

    return ( $cluster, $cluster_sizes, 0 ) if !@empty_clusters;

    my $replacement_indices = qsorti( random($observation_count) )
      ->slice( '0:' . $#empty_clusters )->sever;

    for my $empty_offset ( 0 .. $#empty_clusters ) {
        my $cluster_index = $empty_clusters[$empty_offset];
        my $replacement_index = $replacement_indices->at($empty_offset);
        my $replacement = $data->slice("$replacement_index,:")
          ->sever->squeeze;
        $centroids->slice("$cluster_index,:") .= $replacement->dummy(0);
    }

    printf(
        "minibatch reinitialized %d dead centroids\n",
        scalar @empty_clusters
    ) if $trace;

    $cluster = $data->assign($centroids);
    $cluster_sizes = $cluster->sumover;
    return ( $cluster, $cluster_sizes, scalar @empty_clusters );
}

sub run_kmeans ( $data, $centroid_count, $batch_size = 0, $trace = 0, $tolerance = 1e-3, $iterations = 200 ) {
    return $data->kmeans(
        {
            NCLUS => $centroid_count,
            V     => 0,
        }
    ) if !defined($batch_size) || $batch_size <= 0;

    my $observation_count = $data->dim(0);
    my $effective_batch_size = int($batch_size);
    $effective_batch_size = 1 if $effective_batch_size < 1;
    $effective_batch_size = $observation_count
      if $effective_batch_size > $observation_count;

    my $sample_batch = sub ($rows) {
        my $indices = qsorti( random($observation_count) )
          ->slice( '0:' . ( $rows - 1 ) )->sever;
        return $data->dice_axis( 0, $indices )->sever;
    };

    my $max_iterations = int($iterations);
    $max_iterations = 1 if $max_iterations < 1;
    my $min_iterations = 10;
    my $patience = 5;
    my $relative_tolerance = defined($tolerance) ? 0.0 + $tolerance : 1e-3;
    my $epsilon = 1e-12;
    my $dataset_scale =
      sqrt( ( ( $data * $data )->sum->sclr / $observation_count ) || 0.0 );
    $dataset_scale = 1.0 if $dataset_scale < $epsilon;

    my $seed_batch_size = $effective_batch_size < $centroid_count
      ? $centroid_count
      : $effective_batch_size;
    $seed_batch_size = $observation_count if $seed_batch_size > $observation_count;
    my $seed_batch = $sample_batch->($seed_batch_size);
    my $centroid = initialize_kmeanspp_centroids( $seed_batch, $centroid_count );
    my ($batch_cluster) = repair_empty_centroids( $seed_batch, $centroid, $trace );

    my ( $ss_cv, $batch_last );
    do {
        $batch_last = $batch_cluster;
        ( $centroid, $ss_cv ) = $seed_batch->centroid($batch_cluster);
        $batch_cluster = $seed_batch->assign($centroid);
    } while ( any long(abs( $batch_cluster - $batch_last )));

    my $visit_counts = zeroes( double, $centroid_count );
    my $stable_iterations = 0;

    for my $iteration ( 1 .. $max_iterations ) {
        my $batch = $sample_batch->($effective_batch_size);
        my $previous_centroid = $centroid->copy;
        my $cluster_mask = $batch->assign($centroid);
        my $assignments = $cluster_mask->which_cluster;

        for my $cluster_index ( 0 .. $centroid_count - 1 ) {
            my $member_indices = which( $assignments == $cluster_index );
            next if !$member_indices->nelem;

            my $member_points = $batch->dice_axis( 0, $member_indices );
            my $member_count = $member_indices->nelem;
            my $batch_mean = ( $member_points->sumover / $member_count )
              ->sever->squeeze;

            my $previous_visits = $visit_counts->at($cluster_index);
            my $new_visits = $previous_visits + $member_count;
            my $learning_rate = $member_count / $new_visits;
            my $current_centroid = $centroid->slice("$cluster_index,:")
              ->sever->squeeze;
            my $updated_centroid =
              $current_centroid * ( 1 - $learning_rate ) +
              $batch_mean * $learning_rate;

            $centroid->slice("$cluster_index,:") .= $updated_centroid->dummy(0);
            $visit_counts->set( $cluster_index, $new_visits );
        }

        my $centroid_delta = $centroid - $previous_centroid;
        my $normalized_drift =
          sqrt( ( $centroid_delta * $centroid_delta )->sum->sclr / $centroid_count )
          / $dataset_scale;

        if ($trace) {
          printf(
            "minibatch iteration %d normalized_drift %.6e\n",
            $iteration, $normalized_drift
          );
        }

        if ( $iteration >= $min_iterations
            && $normalized_drift < $relative_tolerance ) {
            $stable_iterations++;
            last if $stable_iterations >= $patience;
        }
        else {
            $stable_iterations = 0;
        }
    }

    my $cluster;
    for my $repair_pass ( 1 .. $centroid_count ) {
      my $reinitialized;
      ( $cluster, undef, $reinitialized ) =
        repair_empty_centroids( $data, $centroid, $trace );
      ( $centroid, $ss_cv ) = $data->centroid($cluster);

      my $reassigned = $data->assign($centroid);
      my $reassigned_sizes = $reassigned->sumover;
      if ( !which( $reassigned_sizes == 0 )->nelem ) {
        $cluster = $reassigned;
        ( $centroid, $ss_cv ) = $data->centroid($cluster);
        last;
      }
    }

    my $ss_key = $data->badflag ? 'ms' : 'ss';
    my $ss_total = $data->badflag
      ? $data->var->average
      : $data->ss->sumover;
    my $r2 = $data->badflag
      ? 1 - $ss_cv->average->average / $ss_total
      : 1 - $ss_cv->sumover->sumover / $ss_total;

    return (
        centroid => $centroid->sever->squeeze,
        cluster  => $cluster->sever->squeeze,
        n        => $cluster->sever->squeeze->sumover,
        R2       => $r2->sever->squeeze,
        $ss_key  => $ss_cv->sever->squeeze,
    );
}

my $database_path;
my $centroid_count;
my $mini_batch = 0;
my $batch_size;
my $mb_trace = 0;
my $tolerance = 1e-3;
my $iterations = 200;
my $help;

GetOptions(
  'database|d=s'  => \$database_path,
  'centroids|c=i' => \$centroid_count,
  'minibatch|m'   => \$mini_batch,
  'batch-size|b=i' => \$batch_size,
  'iterations|i=i' => \$iterations,
  'tolerance|t=f' => \$tolerance,
  'mb-trace'      => \$mb_trace,
  'help|h'        => \$help,
) or usage('Invalid options');

usage()                                             if $help;
usage('Missing required option --database')         if !defined($database_path);
usage("Input file '$database_path' does not exist") if !-f $database_path;
usage('--centroids must be a positive integer')
  if defined($centroid_count) && $centroid_count <= 0;
usage('--batch-size must be a positive integer')
  if defined($batch_size) && $batch_size <= 0;
usage('--iterations must be a positive integer')
  if !defined($iterations) || $iterations <= 0;
usage('--tolerance must be a non-negative number')
  if !defined($tolerance) || $tolerance < 0;

my $total_start = [gettimeofday];
my $payload     = load_payload($database_path);
validate_vector_payload($payload);
my $database = rebuild_vector_database( $payload, 1 );

my $source_count = $database->{meta}{vector_count};
my $vector_dim   = $database->{meta}{vector_dim};

if ( !defined $centroid_count ) {
    $centroid_count = int( sqrt($source_count) ) || 1;
}

usage('--centroids cannot exceed the number of database items')
  if $centroid_count > $source_count;

if ( defined $batch_size ) {
  $mini_batch = 1;
}

my $effective_minibatch_size = 0;
if ($mini_batch) {
  $effective_minibatch_size = defined($batch_size)
    ? $batch_size
    : ( $source_count < 256 ? $source_count : 256 );
}

my $fit_start = [gettimeofday];
printf( "Fitting kmeans with %d centroids on %d vectors of dimension %d...\n",
    $centroid_count, $source_count, $vector_dim );
my %kmeans = run_kmeans(
  $database->{vectors},
  $centroid_count,
  $effective_minibatch_size,
  $mb_trace,
  $tolerance,
  $iterations,
);
my $fit_seconds = tv_interval( $fit_start, [gettimeofday] );
printf( "Finished fitting kmeans in %.6f seconds\n", $fit_seconds );
my $r2 = 0.0 + $kmeans{R2}->sclr;

my $centroid_matrix = $kmeans{centroid}->float;
my $centroid_rows   = $kmeans{centroid}->transpose;
my $centroid_names  = build_centroid_names($centroid_count);
my $assignments     = $kmeans{cluster}->which_cluster;
my $cluster_sizes   = $kmeans{n};
my ( $inverted_list_offsets, $inverted_list_data, $present_centroids ) =
  build_inverted_index($assignments);

say $assignments->shape, " centroid assignments";
my $output_payload = {
    meta => {
        created_at          => scalar localtime,
        format              => 'messagepack',
        storage             => 'packed-float32-le',
        model               => 'kmeans',
        source_database     => $database_path,
        source_vector_count => $source_count,
        vector_dim          => $vector_dim,
        vector_count        => $centroid_count,
        fit_seconds         => 0.0 + $fit_seconds,
        total_seconds       => 0.0,
        r2                  => $r2,
        index_storage       => 'packed-uint32-le',
    },
    names                 => $centroid_names,
    vector_data           => ${ $centroid_rows->get_dataref },
    assignments_data      => ${ $assignments->get_dataref },
    cluster_sizes_data    => ${ $cluster_sizes->get_dataref },
    inverted_list_offsets => ${ $inverted_list_offsets->get_dataref },
    inverted_list_data    => ${ $inverted_list_data->get_dataref },
    present_centroids     => ${ $present_centroids->get_dataref },
};

my $out           = derive_output_path($database_path);
my $total_seconds = tv_interval( $total_start, [gettimeofday] );
$output_payload->{meta}{total_seconds} = 0.0 + $total_seconds;

write_payload( $out, $output_payload );

say "Wrote kmeans centroid database to $out";
say "  source:       $database_path";
say "  items:        $source_count";
say "  dimension:    $vector_dim";
say "  centroids:    $centroid_count";
say "  fit_seconds:  " . sprintf( '%.6f',  $fit_seconds ) . "";
say "  total_seconds:" . sprintf( ' %.6f', $total_seconds ) . "";
say "  r2:           " . sprintf( '%.6f',  $r2 ) . "";
say "  PDL threads:  " . get_autopthread_actual();
