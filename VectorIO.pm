package VectorIO;

use v5.40;

use Exporter 'import';
use File::Path qw(make_path);
use File::Spec;
use Data::MessagePack;
use PDL;
use Readonly;

Readonly my $PDL_FLOAT_SIZE => float->howbig;

our @EXPORT_OK = qw(
    pack_vector_rows
    load_payload
    write_payload
    validate_vector_payload
    validate_kmeans_payload
    rebuild_vector_database
    unpack_inverted_lists
);

sub pack_vector_rows ($vector_rows) {
    my @flat_values = map {
        map { 0.0 + $_ } @$_
    } @$vector_rows;

    return pack('f<*', @flat_values);
}

sub unpack_vector_rows ($blob, $count, $dim) {
    my @values = unpack('f<*', $blob);
    my @rows;

    for my $index (0 .. $count - 1) {
        my $offset = $index * $dim;
        push @rows, [ @values[$offset .. $offset + $dim - 1] ];
    }

    return \@rows;
}

sub load_payload ($path) {
    open my $fh, '<:raw', $path or die "Failed to open input file '$path': $!";
    local $/;
    my $buffer = <$fh>;
    close $fh or die "Failed to close input file '$path': $!";

    return Data::MessagePack->new()->unpack($buffer);
}

sub write_payload ($path, $payload) {
    my ($volume, $directories, undef) = File::Spec->splitpath($path);
    if ($directories) {
        my $dirpath = File::Spec->catpath($volume, $directories, '');
        if (!-d $dirpath) {
            make_path($dirpath) or die "Unable to create output directory '$dirpath': $!";
        }
    }

    my $encoder = Data::MessagePack->new();
    open my $fh, '>:raw', $path or die "Failed to open output file '$path' for writing: $!";
    print {$fh} $encoder->pack($payload)
        or die "Failed to write output file '$path': $!";
    close $fh or die "Failed to close output file '$path': $!";
}

sub validate_vector_payload ($payload) {
    die "Database payload is not a hash reference\n" if ref($payload) ne 'HASH';
    die "Database payload is missing meta information\n" if ref($payload->{meta}) ne 'HASH';
    die "Database payload is missing names\n" if ref($payload->{names}) ne 'ARRAY';
    die "Database payload is missing vector_data\n" if !defined $payload->{vector_data};

    my $count = $payload->{meta}{vector_count};
    my $dim   = $payload->{meta}{vector_dim};

    die "Metadata vector_count is invalid\n" if !defined($count) || $count <= 0;
    die "Metadata vector_dim is invalid\n" if !defined($dim) || $dim <= 0;
    die "Vector count mismatch between metadata and names\n"
        if $count != @{ $payload->{names} };

    my $expected_bytes = $count * $dim * $PDL_FLOAT_SIZE;
    my $actual_bytes = length($payload->{vector_data});
    die "Packed vector data size mismatch\n"
        if $actual_bytes != $expected_bytes;
}

sub validate_kmeans_payload ($payload, $database_count, $vector_dim) {
    validate_vector_payload($payload);
    die "Centroid payload vector dimension mismatch\n"
        if $payload->{meta}{vector_dim} != $vector_dim;
    die "Centroid payload is missing assignments_data\n" if !defined $payload->{assignments_data};
    die "Centroid payload is missing cluster_sizes_data\n" if !defined $payload->{cluster_sizes_data};
    die "Centroid payload is missing inverted_list_offsets\n" if !defined $payload->{inverted_list_offsets};
    die "Centroid payload is missing inverted_list_data\n" if !defined $payload->{inverted_list_data};

    my $centroid_count = $payload->{meta}{vector_count};
    my $expected_assignment_bytes = $database_count * $PDL_FLOAT_SIZE;
    die "Centroid assignments_data size mismatch\n"
        if length($payload->{assignments_data}) != $expected_assignment_bytes;

    my $expected_cluster_size_bytes = $centroid_count * $PDL_FLOAT_SIZE;
    die "Centroid cluster_sizes_data size mismatch\n"
        if length($payload->{cluster_sizes_data}) != $expected_cluster_size_bytes;

    my $expected_offset_bytes = ($centroid_count + 1) * $PDL_FLOAT_SIZE;
    die "Centroid inverted_list_offsets size mismatch\n"
        if length($payload->{inverted_list_offsets}) != $expected_offset_bytes;

    my $expected_index_bytes = $database_count * $PDL_FLOAT_SIZE;
    die "Centroid inverted_list_data size mismatch\n"
        if length($payload->{inverted_list_data}) != $expected_index_bytes;

    my $assignments = [ unpack('L<*', $payload->{assignments_data}) ];
    my $cluster_sizes = [ unpack('L<*', $payload->{cluster_sizes_data}) ];
    my $offsets = [ unpack('L<*', $payload->{inverted_list_offsets}) ];
    my $flat_indices = [ unpack('L<*', $payload->{inverted_list_data}) ];

    die "Centroid assignments length mismatch\n"
        if @$assignments != $database_count;
    die "Centroid cluster_sizes length mismatch\n"
        if @$cluster_sizes != $centroid_count;
    die "Centroid offset count mismatch\n"
        if @$offsets != $centroid_count + 1;
    die "Centroid flat inverted list length mismatch\n"
        if @$flat_indices != $database_count;

    my $seen_assignments = 0;
    for my $centroid_index (0 .. $centroid_count - 1) {
        my $start = $offsets->[$centroid_index];
        my $end = $offsets->[$centroid_index + 1];
        die "Centroid inverted list offsets are not monotonic\n" if $start > $end;
        my @list = $start < $end ? @{ $flat_indices }[$start .. $end - 1] : ();
        die "Centroid inverted list size mismatch\n"
            if @list != $cluster_sizes->[$centroid_index];

        for my $vector_index (@list) {
            die "Invalid vector index in centroid inverted list\n"
                if $vector_index < 0 || $vector_index >= $database_count;
            die "Assignment and inverted list mismatch\n"
                if $assignments->[$vector_index] != $centroid_index;
            $seen_assignments++;
        }
    }

    die "Centroid inverted lists do not cover every database vector\n"
        if $seen_assignments != $database_count;
}

sub rebuild_vector_database ($payload, $transpose = 0) {
    my $rows = unpack_vector_rows(
        $payload->{vector_data},
        $payload->{meta}{vector_count},
        $payload->{meta}{vector_dim},
    );
    my $vectors = pdl($rows)->float;
    $vectors = $vectors->transpose if $transpose;

    return {
        meta    => $payload->{meta},
        names   => [ @{ $payload->{names} } ],
        vectors => $vectors,
    };
}

sub unpack_inverted_lists ($payload) {
    my $offsets = [ unpack('L<*', $payload->{inverted_list_offsets}) ];
    my $flat_indices = [ unpack('L<*', $payload->{inverted_list_data}) ];
    my @lists;

    for my $centroid_index (0 .. $payload->{meta}{vector_count} - 1) {
        my $start = $offsets->[$centroid_index];
        my $end = $offsets->[$centroid_index + 1];
        my @list = $start < $end ? @{ $flat_indices }[$start .. $end - 1] : ();
        push @lists, \@list;
    }

    return \@lists;
}

1;