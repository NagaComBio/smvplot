#!/usr/bin/env python
#
# Copyright (c) 2018 German Cancer Research Center (DKFZ).
#
# Distributed under the MIT License (license terms are at https://github.com/DKFZ-ODCF/IndelCallingWorkflow).
#


# This script generates a png file for each entry in a VCF file. The file
# displays the reads in a bam file around the VCF entry (+-WINDOW_SIZE).
# Reallocation of memry works now
from cmath import e
import os
import sys
import subprocess
import argparse
import random
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plot
from matplotlib import gridspec

try:
	from vaf_from_pysam import vaf_from_pileup
except ImportError:
	from smvplot.vaf_from_pysam import vaf_from_pileup


# Optional dependencies
try:
	import pysam
except ModuleNotFoundError:
	# Handle the case when pysam is not installed
	print("pysam is not installed. Please install it for VAF annotation.")

try:
	import pysamstats
except ModuleNotFoundError:
	# Handle the case when pysamstats is not installed
	print("pysamstats is not installed. Please install it for VAF annotation.")


parsed_arguments = None


def get_args():

	argument_parser = argparse.ArgumentParser(
		description='This script generates a png file for each entry in a vcf file, a bed file or a manually specified region.' )
	argument_parser.add_argument('--bam_paths', metavar='STR', type=str,
			default=None, required=True, help='input list of bam files separated by comma. Maximum 3 BAM files')
	argument_parser.add_argument('--bam_names', metavar='STR', type=str,
			default=None, required=True, help='input list of names separated by comma. Same length as BAM files')
	argument_parser.add_argument('--ref', metavar='FILE', type=str,
			required=True, help='input reference genome file (fastq format)')
	argument_parser.add_argument('--exclude_flag', metavar='INT', type=str,
			default='3840', required=False, help='Exclude the reads with corresponding SAM flags, [default = %(default)s]')
	argument_parser.add_argument('--map_quality', metavar='INT', type=int,
			default='20', required=False, help='Minimum mapping quality for the reads, [default = %(default)s]')
	argument_parser.add_argument('--base_quality', metavar='INT', type=int,
			default='13', required=False, help='Minimum base quality for the variant, [default = %(default)s]')
	argument_parser.add_argument('--max_depth_plot', metavar='INT', type=int,
			default='500', required=False, help='Maximum read depth used to plot the high coverage region, [default = %(default)s]')
	argument_parser.add_argument('--vaf', action='store_true',
			help='Include the VAF of the central position in the plot title. Requires reference genome')
	argument_parser.add_argument('--for_gSmVs', action='store_true',
			help='For the gSmVs workflow used internally in DKFZ, the VAFs are directly sourced from the input VCF.')
	argument_parser.add_argument('--vcf', metavar='FILE', type=str,
			default=None, help='input vcf file ( as an alternative use --bed )')
	argument_parser.add_argument('--bed', metavar='FILE', type=str,
			default=None, help='input bed file ( as an alternative use --vcf )')
	argument_parser.add_argument('--annotations', metavar='FILE', type=str,
			default=None, help='Annotation track in bed format is indexed with a tabix. The fourth column could contain the annotation text for the segments. A comma can separate multiple files.')
	argument_parser.add_argument('--annotation_names', metavar='STR', type=str,
			default=None, help='annotation names separated by comma. Same length as annotation files')
	argument_parser.add_argument('--prefix', metavar='PREFIX', type=str,
			default="smvplot", help='target directory and file name prefix for generated output files, [default = %(default)s]')
	argument_parser.add_argument('--window', metavar='N', type=int,
			default=100, help='the output file for position X will show the region [X-window,X+window], [default = %(default)d]')
	argument_parser.add_argument('--samtoolsbin', metavar='N', type=str,
			default="samtools", help='the path to the samtools binary, [default = %(default)s]')
	argument_parser.add_argument('--tabixbin', metavar='N', type=str,
			default="tabix", help='the path to the tabix binary, [default = %(default)s]')
	argument_parser.add_argument('region', nargs='?', type=str,
			default=None, help='syntax either \'chr:start-end\' or \'chr:center\', use --vcf or --bed for more convenience')
	argument_parser.add_argument('--plot_dir', metavar='DIR', type=str,
			default="./", help='subfolder for the plots')
	argument_parser.add_argument('--out_format', metavar='STR', type=str,
			default='pdf', required=False, help='Output format of the plot, [default = %(default)s]')
	argument_parser.add_argument('--out_filename', metavar='STR', type=str,
			default=None, required=False, help='Output filename of the plot, [default = %(default)s]')
	argument_parser.add_argument('--ref_base', metavar='STR', type=str,
			default='', required=False, help='Reference base for the variant entry, [default = %(default)s]')
	argument_parser.add_argument('--alt_base', metavar='STR', type=str,
			default='', required=False, help='Alternate base for the variant entry, [default = %(default)s]')
	argument_parser.add_argument('--sort_by_variant', action='store_true',
			help='Sort the reads based on the variant base')
	argument_parser.add_argument('--bam_types', metavar='STR', type=str,
			default='auto', required=False, help='input list of BAM types (dna, rna, auto) separated by comma. Same length as BAM files or single value applied to all, [default = %(default)s]')
	argument_parser.add_argument('--read_color_by', metavar='STR', type=str,
			default='auto', choices=['auto', 'strand', 'pair', 'none'], required=False,
			help='How to color reads: auto (IGV-like: DNA by read strand, RNA by first-of-pair strand), strand, pair, none, [default = %(default)s]')
	argument_parser.add_argument('--read_color_scheme', metavar='STR', type=str,
			default='igv', choices=['igv', 'grey'], required=False,
			help='Color scheme for reads: igv (pink/blue for strand, green/purple for pair) or grey (monochrome shades), [default = %(default)s]')
	argument_parser.add_argument('--shade_variant_by_baseq', action='store_true',
			help='Shade each mismatch (variant) base by its base quality: higher quality is drawn darker/more opaque, lower quality fainter. Deletions carry no base quality and are unaffected.')



	parsed_arguments = argument_parser.parse_args()

	if len(parsed_arguments.bam_paths.split(',')) != len(parsed_arguments.bam_names.split(',')):
		print("-"*80)
		print("ERROR: Length of '--bam_paths' should match the length of '--bam_names'")
		print("-"*80)
		argument_parser.print_help()
		sys.exit()

	# check if the BAM files exit in the system, else remove the names from bam_names
	bam_paths = parsed_arguments.bam_paths.split(',')
	bam_names = parsed_arguments.bam_names.split(',')

	# Process bam_types
	bam_types_raw = [t.strip().lower() for t in parsed_arguments.bam_types.split(',')]
	if len(bam_types_raw) == 1:
		bam_types = bam_types_raw * len(bam_paths)
	elif len(bam_types_raw) == len(bam_paths):
		bam_types = bam_types_raw
	else:
		print("-" * 80)
		print("ERROR: Length of '--bam_types' should match the length of '--bam_paths' or be a single value")
		print("-" * 80)
		argument_parser.print_help()
		sys.exit()

	for t in bam_types:
		if t not in ['dna', 'rna', 'auto']:
			print("-" * 80)
			print(f"ERROR: Invalid bam_type '{t}'. Allowed values are 'dna', 'rna', 'auto'")
			print("-" * 80)
			argument_parser.print_help()
			sys.exit()

	bam_paths_new, bam_names_new, bam_types_new = [], [], []

	for path, name, btype in zip(bam_paths, bam_names, bam_types):
			if path[-3:] == 'bam' or path[-4:] == 'cram':
					bam_paths_new.append(path)
					bam_names_new.append(name)
					bam_types_new.append(btype)
			else:
					print(f"WARNING: BAM file {path} does not end with '.bam' or '.cram'")

	if len(bam_paths_new) == 0:
			print("-"*80)
			print("ERROR: No BAM files found")
			print("-"*80)
			argument_parser.print_help()
			sys.exit()
	parsed_arguments.bam_paths = ','.join(bam_paths_new)
	parsed_arguments.bam_names = ','.join(bam_names_new)
	parsed_arguments.bam_types = ','.join(bam_types_new)

	if parsed_arguments.annotations:
		if len(parsed_arguments.annotations.split(',')) != len(parsed_arguments.annotation_names.split(',')):
			print("-"*80)
			print("ERROR: Length of '--annotations' should match the length of '--annotation_names'")
			print("-"*80)
			argument_parser.print_help()
			sys.exit()

	return(parsed_arguments)

class ReferenceBuffer(object):

	def __init__( self, filename, chromosome ):

		self.samtools_call = [ parsed_arguments.samtoolsbin, "faidx", filename ]
		self.chromosome    = chromosome;
		self.offset        = 0
		self.sequence      = ""

	def __getitem__( self, pos ):

		if len(self.sequence) > pos - self.offset >= 0:

			return self.sequence[ pos - self.offset ]

		else:

			# To accomodate the smaller contigs
			try:
				region = "%s:%i-%i" % ( self.chromosome, pos - 1000, pos + 1000 )
				call   = self.samtools_call + [ region ]
				output = subprocess.check_output( call, encoding='UTF-8' )
				self.sequence = "".join( output.split('\n')[1:] ).upper()
				self.offset   = max( 0, pos - 1000 )
			except:
					region = self.chromosome
					call   = self.samtools_call + [ region ]
					output = subprocess.check_output( call, encoding='UTF-8' )
					self.sequence = "".join( output.split('\n')[1:] ).upper()
					self.offset = 1

			if pos - self.offset >= len(self.sequence):
				return "N"
			else:
				return self.sequence[ pos - self.offset ]


def variation_af(bam, chr, pos, map_quality, base_quality):
	"""Calculate the allele frequency of a variant in a set of BAM files.

	Args:
		bams (list): List of BAM files.
		chr (str): Chromosome.
		pos (int): Position.

	Returns:
		float: Allele frequency.
	"""

	# Iterate over the BAM files

	pos_zero = pos - 1

	variant_info = pysamstats.load_variation(bam,
					  chrom = chr,
						start = pos_zero,
						end = pos,
						fafile = parsed_arguments.ref,
						min_mapq = map_quality,
						min_baseq = base_quality)

	# variant info details from pysamstats out
	# REF to https://github.com/alimanfoo/pysamstats/blob/2e0980933494d9ce71639eed8c739ce9c9aa4617/pysamstats/opt.pyx#L515

	# Iterate over the list and tuple[1] == pos_zero
	try:
		variant_info_zero = [v for v in variant_info if v[1] == pos_zero][0]
	except:
		variant_info_zero = None
		Warning("No read support at position %s:%s in the %s BAM file" % (chr, pos, bam))

	read_count_ref = 0
	read_count_alt = 0

	if variant_info_zero is not None:
		# ref coverage count
		read_count_ref = variant_info_zero[3]

		if variant_info_zero[7] > 0 or variant_info_zero[11] > 0:
			# If it a mismatch
			if variant_info_zero[7] > variant_info_zero[11]:
				read_count_alt = variant_info_zero[7]
			# If it is an insertion
			elif variant_info_zero[11] > variant_info_zero[7]:
				read_count_alt = variant_info_zero[11]
		# A deletion perhaps
		else:
			# Check the next position
			try:
				variant_info_one = [v for v in variant_info if v[1] == pos][0]
			except:
				variant_info_one = None
				Warning("No read support at position %s:%s in the %s BAM file" % (chr, pos, bam))

			if variant_info_one is not None:
				if variant_info_one[9] > 0:
					read_count_ref = variant_info_one[3]
					read_count_alt = variant_info_one[9]

	variant_af = float(read_count_alt) / (read_count_ref) if (read_count_ref) > 0 else 0.0
	return variant_af


def get_annotations(region):
	annotations = []
	if parsed_arguments.annotations:
		annotation_files = parsed_arguments.annotations.split(',')
		for annotation_file in annotation_files:
			call = [parsed_arguments.tabixbin, annotation_file, region]
			output = subprocess.check_output(call, encoding='UTF-8')

			if not output:
				if region[:3] == "chr":
					call[2] = call[2][3:]
				else:
					call[2] = "chr" + call[2]

				output = subprocess.check_output(call, encoding='UTF-8')

			annotations.append(
				[[line.split('\t')[3], int(line.split('\t')[1]), int(line.split('\t')[2])]
				 for line in output.split('\n') if len(line.split('\t')) >= 3]
			)

	return annotations


def pack_annotation_levels(anns):
	"""Assign each annotation segment to a stacking level (IGV "expanded" view).

	Overlapping segments are placed on different levels so none are hidden.
	Segments are neither merged nor grouped; each keeps its own box and label.
	The 4th-column text is used as-is by the caller.

	Args:
		anns (list): segments as [label, start, end].

	Returns:
		list: one level (0-based, int) per segment, in the same order as ``anns``.
	"""
	rows_end = []
	levels = [0] * len(anns)
	# Place segments left-to-right so earlier ones fill the lower levels first.
	for k in sorted(range(len(anns)), key=lambda j: (anns[j][1], anns[j][2])):
		start, end = anns[k][1], anns[k][2]
		placed = False
		for r in range(len(rows_end)):
			# A segment fits on a level if it starts strictly after that level's
			# last occupied position (adjacent segments do not count as overlap).
			if start > rows_end[r]:
				levels[k] = r
				rows_end[r] = end
				placed = True
				break
		if not placed:
			levels[k] = len(rows_end)
			rows_end.append(end)
	return levels



def parse_cigar( cigar, pos, r_left, r_right):

	cigar_struct = [["", None]]
	# Adding a flanking region
	r_left = r_left - 10
	r_right = r_right + 10

	for char in cigar:
		# If the char is a number(in str form), add it to the last number as string
		# If the char is a letter, then convert the last number to int and add the letter
		# This cycle completes lenght of the cigar and the type of the cigar
		if "0" <= char <= "9":

			if type(cigar_struct[-1][0]) != str:

				cigar_struct.append([ "", None ])

			cigar_struct[-1][0] = cigar_struct[-1][0] + char

		else:

			cigar_struct[-1][0] = int( cigar_struct[-1][0] )
			cigar_struct[-1][1] = char

	if cigar_struct[-1][1] == None:

		del cigar_struct[-1]

	abs_pos = pos
	rel_pos = 0

	# If the first cigar is soft clipped, then the absolute position is shifted
	if cigar_struct[0][1] == 'S':
		abs_pos -= cigar_struct[0][0]

	cigar_struct2 = []

	# Iterate over the cigar structure
	for n,t in cigar_struct:

		# If the cigar is a match or a soft clipped, then add the position to the list
		if t in ['M','S']:

			for m in range(n):
				if r_left <= abs_pos+m <= r_right:
					cigar_struct2.append( (t,abs_pos+m, rel_pos+m) )

			abs_pos += n
			rel_pos += n

		elif t == 'D':

			for m in range(n):
				if r_left <= abs_pos+m <= r_right:
					cigar_struct2.append( (t,abs_pos+m, rel_pos) )

			abs_pos += n

		elif t == 'I':

			cigar_struct2.append( (t,abs_pos, rel_pos) )

			for m in range(1,n):
				if r_left <= abs_pos <= r_right:
					cigar_struct2.append( ('i',abs_pos, rel_pos+m) )

			rel_pos += n

		elif t == "N":
			for m in range(n):
				if r_left <= abs_pos+m <= r_right:
					cigar_struct2.append((t, abs_pos+m, rel_pos))
			abs_pos += n

	return cigar_struct2



def plot_histogram( cigars, ax, ax_id):

	if ax_id == 0:
		hist_color_codes = ['lightblue', 'darkblue', 'blue']
	elif ax_id == 1:
		hist_color_codes = ['lightcoral', 'darkred', 'red']
	elif ax_id == 2:
		hist_color_codes = ['lightgreen', 'darkgreen', 'green']

	points_deleted   = []
	points_clipped   = []
	points_unclipped = []

	for cigar in cigars:

		for (c_type, abs_pos, rel_pos) in cigar:

			if c_type in ['M']:
				points_deleted.append( abs_pos )
				points_clipped.append( abs_pos )
				points_unclipped.append( abs_pos )
			elif c_type in 'D':
				points_clipped.append( abs_pos )
				points_unclipped.append( abs_pos )
			elif c_type in ['S']:
				points_unclipped.append( abs_pos )

	points_deleted = sorted( points_deleted )
	points_clipped = sorted( points_clipped )
	points_unclipped = sorted( points_unclipped )

	min_unclipped = min( points_unclipped ) if len(points_unclipped) > 0 else 0
	max_unclipped = max( points_unclipped ) if len(points_unclipped) > 0 else 0

	histogram_deleted = [0] * ( 1 + max_unclipped - min_unclipped )
	histogram_clipped = [0] * ( 1 + max_unclipped - min_unclipped )
	histogram_unclipped = [0] * ( 1 + max_unclipped - min_unclipped )

	for p in points_deleted:

		histogram_deleted[ p - min_unclipped ] += 1

	for p in points_clipped:

		histogram_clipped[ p - min_unclipped ] += 1

	for p in points_unclipped:

		histogram_unclipped[ p - min_unclipped ] += 1


	original_x         = range( min_unclipped, max_unclipped + 1 )
	subdivided_x       = [ a+b for a in original_x for b in [-0.33,0.33]]

	smooth_unclipped = [ x for x in histogram_unclipped for y in [0,1] ]
	smooth_clipped   = [ x for x in histogram_clipped for y in [0,1] ]
	smooth_deleted   = [ x for x in histogram_deleted for y in [0,1] ]

	ax.fill_between( subdivided_x, 0, smooth_unclipped, color=hist_color_codes[0] )
	ax.fill_between( subdivided_x, 0, smooth_clipped, color=hist_color_codes[1] )
	ax.fill_between( subdivided_x, 0, smooth_deleted, color=hist_color_codes[2] )
	ax.set_ylim( ymin=0 )



BAM_TYPE_CACHE = {}


def detect_bam_type(bam_path, samtoolsbin="samtools", samtools_reads=None):
	"""
	Detect whether a BAM is DNA or RNA.
	Checks:
	1. Reads in the queried region:
	   - Spliced CIGAR ('N')
	   - Splice tags ('XS:A:+', 'XS:A:-', 'jI:B:i', 'jM:B:c')
	2. BAM header @PG lines for RNA aligners (STAR, hisat2, tophat, rnastar)
	Falls back to 'dna'.
	"""
	if bam_path in BAM_TYPE_CACHE:
		return BAM_TYPE_CACHE[bam_path]

	if samtools_reads:
		for read in samtools_reads:
			if len(read) > 5 and 'N' in read[5]:
				BAM_TYPE_CACHE[bam_path] = 'rna'
				return 'rna'
			if len(read) > 11:
				for tag in read[11:]:
					if tag.startswith('XS:A:') or tag.startswith('jI:B:') or tag.startswith('jM:B:'):
						BAM_TYPE_CACHE[bam_path] = 'rna'
						return 'rna'

	try:
		header_call = [samtoolsbin, "view", "-H", bam_path]
		header_output = subprocess.check_output(header_call, encoding='UTF-8', stderr=subprocess.DEVNULL)
		rna_keywords = ['STAR', 'hisat2', 'HISAT2', 'tophat', 'TopHat', 'rnastar', 'RNA-STAR']
		for line in header_output.split('\n'):
			if line.startswith('@PG'):
				for kw in rna_keywords:
					if kw in line:
						BAM_TYPE_CACHE[bam_path] = 'rna'
						return 'rna'
	except Exception:
		pass

	BAM_TYPE_CACHE[bam_path] = 'dna'
	return 'dna'


def sort_reads_by_variant(cigars, sequences, region_center, ref_base, alt_base, reference_function):
	"""Order reads by their call at ``region_center`` in an IGV-like "sort by base" fashion.

	Returns a list of the original read indices in plotting order.

	Grouping rules:
	  * SNV: reads carrying the called ``alt_base`` first, then the remaining
	    non-reference bases grouped together by base identity (so all C's cluster,
	    all A's cluster, ...), then reference reads, then reads not covering the site.
	  * Indel: reads carrying the called indel (matching type and length) first,
	    then the remaining indels grouped by type (insertion/deletion) and then by
	    indel length (so each distinct indel length clusters together), then
	    reference reads spanning the site, then reads not covering it.
	  * MNV: reads whose substring matches ``alt_base`` first, then the rest.
	"""
	is_indel = len(ref_base) != len(alt_base)
	is_mnv = (not is_indel) and len(alt_base) > 1

	# Describe the called indel so reads carrying it can be prioritised first,
	# mirroring how the SNV branch puts ``alt_base`` reads at the top.
	called_indel_type = None
	called_indel_len = 0
	if is_indel:
		if len(alt_base) > len(ref_base):
			called_indel_type, called_indel_len = 'I', len(alt_base) - len(ref_base)
		else:
			called_indel_type, called_indel_len = 'D', len(ref_base) - len(alt_base)

	try:
		ref_at_center = reference_function[region_center]
	except Exception:
		ref_at_center = None

	def call_at_center(read_cigar, sequence):
		"""Describe what a read shows at the center: (covers, base, rel_center, indel_type, indel_len)."""
		covers = False
		base = None
		rel_center = None
		for (c_type, abs_pos, rel_pos) in read_cigar:
			if abs_pos == region_center and c_type == 'M':
				covers = True
				base = sequence[rel_pos]
				rel_center = rel_pos
			elif abs_pos == region_center and c_type == 'D':
				covers = True
				base = 'D'

		indel_type = None
		indel_len = 0
		if is_indel:
			# Indel events are anchored at center+1 (matches the existing convention).
			ins_len = sum(1 for (t, a, r) in read_cigar
						  if a == region_center + 1 and t in ('I', 'i'))
			del_positions = sorted(a for (t, a, r) in read_cigar
								   if t == 'D' and a >= region_center + 1)
			del_len = 0
			expected = region_center + 1
			for a in del_positions:
				if a == expected:
					del_len += 1
					expected += 1
				else:
					break
			if ins_len > 0:
				covers, indel_type, indel_len = True, 'I', ins_len
			elif del_len > 0:
				covers, indel_type, indel_len = True, 'D', del_len

		return covers, base, rel_center, indel_type, indel_len

	keys = []
	for i, (read_cigar, sequence) in enumerate(zip(cigars, sequences)):
		covers, base, rel_center, indel_type, indel_len = call_at_center(read_cigar, sequence)

		if is_indel:
			if indel_type is not None:
				# The called indel (matching type and length) sorts first, then the
				# remaining indels grouped by type (insertions, then deletions) and length.
				is_called = (indel_type == called_indel_type and indel_len == called_indel_len)
				match_rank = 0 if is_called else 1
				type_rank = 0 if indel_type == 'I' else 1
				key = (0, match_rank, type_rank, indel_len, i)
			elif covers:
				key = (1, 0, 0, 0, i)   # reference reads spanning the site
			else:
				key = (2, 0, 0, 0, i)   # reads not covering the site
		elif is_mnv:
			is_alt = (rel_center is not None
					  and rel_center + len(alt_base) <= len(sequence)
					  and sequence[rel_center:rel_center + len(alt_base)] == alt_base)
			if is_alt:
				key = (0, '', i)
			elif covers:
				key = (1, '', i)
			else:
				key = (2, '', i)
		else:  # SNV (and the bare --sort_by_variant case with no ref/alt given)
			if not covers or base is None:
				key = (3, '', i)                 # reads not covering the site
			elif base == alt_base:
				key = (0, '', i)                 # the called variant
			elif ref_at_center is not None and base != ref_at_center:
				key = (1, base, i)               # other non-reference bases, grouped by base
			else:
				key = (2, '', i)                 # reference reads

		keys.append(key)

	return [k[-1] for k in sorted(keys)]


def plot_cigars(cigars, sequences, base_quals, reverses, flags, bam_type, ax, reference_function, region_center, region_chrom, read_names, read_names_vaf):
	patches = []
	patch_colors = []

	right_limits = [0] * len(cigars)
	basepair_colors = { 'A':"#009600", 'C':"#3030fe", 'G':"#d17105", 'T':"#ff0000", 'N':"#00ffff" }
	rname_inside_region = []

	for read_cigar, rname in zip(cigars, read_names):
		for position_cigar in read_cigar:
			c_type, abs_pos, rel_pos = position_cigar
			if abs_pos == region_center:
				rname_inside_region.append(rname)
				break
			elif abs_pos == (region_center + 1) and (len(parsed_arguments.alt_base) != len(parsed_arguments.ref_base)) and (c_type == 'I' or c_type == 'D'):
				rname_inside_region.append(rname)
				break

	if parsed_arguments.sort_by_variant:
		order = sort_reads_by_variant(cigars, sequences, region_center,
									  parsed_arguments.ref_base, parsed_arguments.alt_base,
									  reference_function)
		# Sort all read attributes consistently
		cigars_sorted = [cigars[i] for i in order]
		sequences_sorted = [sequences[i] for i in order]
		base_quals_sorted = [base_quals[i] for i in order]
		read_names_sorted = [read_names[i] for i in order]
		reverses_sorted = [reverses[i] for i in order]
		flags_sorted = [flags[i] for i in order]
	else:
		cigars_sorted = cigars
		sequences_sorted = sequences
		base_quals_sorted = base_quals
		read_names_sorted = read_names
		reverses_sorted = reverses
		flags_sorted = flags

	# Determine coloring mode
	color_by = parsed_arguments.read_color_by
	if color_by == 'auto':
		# IGV-like default (both share the same pink/blue codes):
		#   DNA -> each read's own strand
		#   RNA -> first-of-pair strand, so both mates of a fragment share
		#          one color reflecting the transcript direction.
		mode = 'fop_strand' if bam_type == 'rna' else 'strand'
	else:
		mode = color_by

	# Determine color scheme palettes
	if parsed_arguments.read_color_scheme == 'igv':
		# IGV scheme:
		# DNA strand: Pink & Blue
		col_dna_fwd = "#e69696"   # Soft pink / red (positive strand)
		col_dna_rev = "#9696e6"   # Soft blue (negative strand)
		# RNA pair: Green & Purple
		col_rna_r1  = "#88c999"   # Soft green (first in pair R1)
		col_rna_r2  = "#b39ddb"   # Soft purple / mauve (second in pair R2)
		col_unpaired = "#aaaaaa"  # Neutral grey
		col_none     = "#aaaaaa"
		col_filtered = "#f0f0f0"
	else:
		# Grey shades:
		# DNA strand: Light & Dark grey
		col_dna_fwd = "#c8c8c8"   # Light grey
		col_dna_rev = "#707070"   # Dark grey
		# RNA pair: Cool slate & Dark slate
		col_rna_r1  = "#a0b0bc"   # Cool slate grey
		col_rna_r2  = "#506070"   # Dark slate grey
		col_unpaired = "#a0a0a0"  # Neutral grey
		col_none     = "#c8c8c8"
		col_filtered = "#f0f0f0"

	def mismatch_alpha(base_qual, rel_pos, default):
		"""Map a base's Phred quality to a draw alpha (higher quality -> more opaque/darker).

		Returns ``default`` when quality shading is off or the quality is unavailable.
		"""
		if not parsed_arguments.shade_variant_by_baseq:
			return default
		if base_qual is None or base_qual == '*' or rel_pos >= len(base_qual):
			return default
		phred = ord(base_qual[rel_pos]) - 33
		MAX_BASEQ = 40.0   # Illumina base qualities effectively cap here
		MIN_ALPHA = 0.15   # keep very-low-quality bases faintly visible
		q = max(0.0, min(float(phred), MAX_BASEQ))
		return MIN_ALPHA + (1.0 - MIN_ALPHA) * (q / MAX_BASEQ)

	for cigar, sequence, base_qual, reverse, flag, rname in zip(cigars_sorted, sequences_sorted, base_quals_sorted, reverses_sorted, flags_sorted, read_names_sorted):

		for j in range(len(cigars)):
			if right_limits[j] <= cigar[0][1]:
				line = j
				break

		clipped_cigar = [ (t,a,r) for (t,a,r) in cigar if t != 'S' ]

		right_limits[line] = cigar[-1][1] + 10

		# Check if read was excluded from VAF calculation
		if rname in rname_inside_region and rname not in read_names_vaf:
			read_color = col_filtered
		else:
			if mode == 'strand':
				read_color = col_dna_rev if reverse else col_dna_fwd
			elif mode == 'fop_strand':
				# First-of-pair strand: for R2 use the mate (= first-of-pair)
				# reverse flag (0x20); otherwise use this read's own strand.
				fop_reverse = bool(flag & 0x20) if (flag & 0x80) else reverse
				read_color = col_dna_rev if fop_reverse else col_dna_fwd
			elif mode == 'pair':
				if flag & 0x40:  # First in pair (R1)
					read_color = col_rna_r1
				elif flag & 0x80:  # Second in pair (R2)
					read_color = col_rna_r2
				else:  # Single-end / unpaired
					read_color = col_unpaired
			else:  # 'none'
				read_color = col_none

		cigar_to_draw = clipped_cigar if len(clipped_cigar) > 0 else cigar
		ax.barh( -line, cigar_to_draw[-1][1]-cigar_to_draw[0][1]+1, height=1, left=cigar_to_draw[0][1]-0.5, color=read_color, linewidth=0 )

		for (c_type,abs_pos,rel_pos) in cigar:
			if c_type == 'D':
				ax.barh( -line, 1, height=1, left=abs_pos-0.5, color="#505050", linewidth=0 )
			elif c_type == 'M' and sequence[rel_pos] != reference_function[abs_pos]:
				ax.barh( -line, 1, height=1, left=abs_pos-0.5, color=basepair_colors[sequence[rel_pos]], linewidth=0, alpha=mismatch_alpha(base_qual, rel_pos, 0.5) )
			elif c_type == 'S' and sequence[rel_pos] != reference_function[abs_pos]:
				ax.barh( -line, 1, height=1, left=abs_pos-0.5, color=basepair_colors[sequence[rel_pos]], linewidth=0, alpha=0.1 )
			elif c_type == 'N':
				ax.barh( -line, 1, height=1, left=abs_pos-0.5, color="#f0fdff", linewidth=0 )

		for (c_type,abs_pos,rel_pos) in cigar:
			if c_type == 'I':
				ax.barh( -line, 0.6, height=1, left=abs_pos-0.8, fill=False, linewidth=1 )

		ax.barh( -line, cigar[-1][1]-cigar[0][1]+1, height=1, left=cigar[0][1]-0.5, fill=False, linewidth=0 )

		if reverse:
			patches.append( matplotlib.patches.Polygon( [(cigar[0][1]-0.5,-line),(cigar[0][1]-0.5,1-line),(cigar[0][1]-1.5,0.5-line)] ) )
			patches.append( matplotlib.patches.Polygon( [(cigar[-1][1]+0.5,1-line),(cigar[-1][1]+1,1-line),(cigar[-1][1]+0.5,0.5-line)] ) )
			patches.append( matplotlib.patches.Polygon( [(cigar[-1][1]+0.5,-line),(cigar[-1][1]+1,-line),(cigar[-1][1]+0.5,0.5-line)] ) )
		else:
			patches.append( matplotlib.patches.Polygon( [(cigar[-1][1]+0.5,-line),(cigar[-1][1]+0.5,1-line),(cigar[-1][1]+1.5,0.5-line)] ) )
			patches.append( matplotlib.patches.Polygon( [(cigar[0][1]-0.5,1-line),(cigar[0][1]-1,1-line),(cigar[0][1]-0.5,0.5-line)] ) )
			patches.append( matplotlib.patches.Polygon( [(cigar[0][1]-0.5,-line),(cigar[0][1]-1,-line),(cigar[0][1]-0.5,0.5-line)] ) )
		patch_colors.extend([read_color, read_color, read_color])

	collection = matplotlib.collections.PatchCollection( patches, linewidths=0.5, edgecolors="black", facecolors=patch_colors )
	ax.add_collection( collection )

	ax.set_ylim( ymin=( 1 - len([ l for l in right_limits if l > 0 ]) ), ymax=1 )
	ax.set_yticks([])





def plot_region(region_chrom, region_center, region_left, region_right, plot_title, VAFs=[]):
	region_string = "%s:%i-%i" % (region_chrom, region_left, region_right)
	annotations = get_annotations(region_string)
	# Stack overlapping annotation segments onto separate levels (IGV "expanded").
	annotation_packings = [pack_annotation_levels(anns) for anns in annotations]
	annotation_levels = [(max(levels) + 1 if levels else 1) for levels in annotation_packings]
	basepair_colors = {'A': "#009600", 'C': "#3030fe", 'G': "#d17105", 'T': "#ff0000", 'N': "#00ffff"}

	bam_paths = parsed_arguments.bam_paths.split(",")
	bam_names = parsed_arguments.bam_names.split(",")
	bam_types = parsed_arguments.bam_types.split(",")

	annotation_idx = []

	if len(bam_paths) == 3:
		fig = plot.figure(figsize=(19.2, 16.2 + sum(annotation_levels)))
		rows = 10
		cols = 3
		h_ratios = [1, 5, 15, 2, 5, 15, 2, 5, 15]
		ax_indices = [1, 2, 4, 5, 7, 8]
		if annotations:
			ann_index = 10
			for i in range(0, len(annotations)):
				ax_indices += [ann_index + i * 2]
				annotation_idx.append(ann_index + i * 2)
	elif len(bam_paths) == 2:
		fig = plot.figure(figsize=(19.2, 10.8 + sum(annotation_levels)))
		rows = 7
		cols = 3
		h_ratios = [1, 5, 15, 2, 5, 15]
		ax_indices = [1, 2, 4, 5]
		if annotations:
			ann_index = 7
			for i in range(0, len(annotations)):
				ax_indices += [ann_index + i * 2]
				annotation_idx.append(ann_index + i * 2)
	else:
		fig = plot.figure(figsize=(19.2, 5.4 + sum(annotation_levels)))
		rows = 4
		cols = 3
		h_ratios = [1, 5, 15]
		ax_indices = [1, 2]
		if annotations:
			ann_index = 4
			for i in range(0, len(annotations)):
				ax_indices += [ann_index + i]
				annotation_idx.append(ann_index + i)

	if annotations:
		rows += 2 * len(annotations)
		# The track row height scales with its number of stacked levels so
		# expanded (overlapping) annotations stay readable.
		for lv in annotation_levels:
			h_ratios += [2, lv]

	h_ratios += [1]

	grid = gridspec.GridSpec(rows, cols, height_ratios=h_ratios, hspace=0,
							 width_ratios=[1, 42, 1], wspace=0,
							 left=0, right=1, bottom=0, top=1)

	ax = [plot.subplot(grid[i, 1]) for i in ax_indices]

	reference_buffer = ReferenceBuffer(parsed_arguments.ref, region_chrom)
	visible_basepairs = [reference_buffer[i] for i in range(region_left, region_right + 1)]

	for idx, bam in enumerate(bam_paths):
		samtools_call = (parsed_arguments.samtoolsbin, "view",
						 "-q", str(parsed_arguments.map_quality),
						 "-F", parsed_arguments.exclude_flag, bam, region_string)

		samtools_output = subprocess.check_output(samtools_call, encoding='UTF-8')
		samtools_output = [line.split('\t') for line in samtools_output.split('\n')]
		samtools_reads = [line for line in samtools_output if len(line) > 5]

		region_read_counts = len(samtools_reads)
		if region_read_counts > parsed_arguments.max_depth_plot:
			print("*" * 80)
			print("Warning: too many reads in region %s, %s reads" % (region_string, region_read_counts))
			print("Warning: Taking a random of %s reads for plotting and histogram is still based on the original counts" % parsed_arguments.max_depth_plot)
			print("*" * 80)
			random_indices = random.sample(range(region_read_counts), parsed_arguments.max_depth_plot)
			samtools_reads_r = [samtools_reads[i] for i in sorted(random_indices)]

			samtools_read_plot = samtools_reads_r
			samtools_read_hist = samtools_reads
		else:
			samtools_read_plot = samtools_reads
			samtools_read_hist = samtools_reads


		plot_title_vaf = plot_title
		# Add all the read names to a list
		read_names_vaf = [ read[0] for read in samtools_read_plot ]

		if parsed_arguments.vaf:
			if parsed_arguments.for_gSmVs:
				if VAFs[idx] == ".":
					VAFs[idx] = "0.0"
				else:
					VAFs[idx] = str(round(float(VAFs[idx]), 4))
				plot_title_vaf = "%s - VAF=%s" % (plot_title, VAFs[idx])
			else:
				#vaf = variation_af(bam, region_chrom, region_center, parsed_arguments.map_quality, parsed_arguments.base_quality)
				# vaf_from_pileup(args.cram_file, args.ref_file, args.chrom, args.pos, args.var_ref, args.var_alt)
				read_names_vaf, alt_count, total_depth, vaf = vaf_from_pileup(bam,
																			parsed_arguments.ref,
																			region_chrom,
																			region_center,
																			parsed_arguments.ref_base,
																			parsed_arguments.alt_base,
																			parsed_arguments.map_quality,
																			parsed_arguments.base_quality)
				vaf = str(round(vaf, 4))
				plot_title_vaf = "%s - VAF=%s (%s/%s)" % (plot_title, vaf, alt_count, total_depth)

		# Determine BAM type for current track
		cur_bam_type = bam_types[idx] if idx < len(bam_types) else 'auto'
		if cur_bam_type == 'auto':
			cur_bam_type = detect_bam_type(bam, parsed_arguments.samtoolsbin, samtools_read_hist)

		# Plot the histogram and the cigars
		plot_histogram([parse_cigar(read[5], int(read[3]), region_left, region_right) for read in samtools_read_hist if read[5] != "*"], 
						ax[idx * 2],
						idx)
		plot_cigars([parse_cigar(read[5], int(read[3]), region_left, region_right) for read in samtools_read_plot if read[5] != "*"],
					[read[9] for read in samtools_read_plot if read[5] != "*"],
					[read[10] for read in samtools_read_plot if read[5] != "*"],
					[bool(int(read[1]) & 0x10) for read in samtools_read_plot if read[5] != "*"],
					[int(read[1]) for read in samtools_read_plot if read[5] != "*"],
					cur_bam_type,
					ax[idx * 2 + 1], reference_buffer, region_center, region_chrom,
					[read[0] for read in samtools_read_plot if read[5] != "*"],
					read_names_vaf)


		if len(bam_paths) >= 2:
			if idx == 0:
				ax[idx * 2].set_title("%s - %s" % (plot_title_vaf, bam_names[0]))
			elif idx == 1:
				ax[idx * 2].set_title("%s - %s" % (plot_title_vaf, bam_names[1]))
			elif idx == 2:
				ax[idx * 2].set_title("%s - %s" % (plot_title_vaf, bam_names[2]))
		else:
			ax[idx * 2].set_title("%s - %s" % (plot_title_vaf, bam_names[0]))
		ax[idx * 2].set_xticks([])
		ax[idx * 2].yaxis.set_tick_params(labelleft=True, labelright=True)
		ax[idx * 2].ticklabel_format(style='plain', axis='x', useOffset=False)

		ax[idx * 2 + 1].xaxis.set_tick_params(width=0)
		ax[idx * 2 + 1].set_xticks([i for i in range(region_left, region_right + 1)])
		ax[idx * 2 + 1].xaxis.set_ticklabels(visible_basepairs, fontfamily="monospace")

		for tick in ax[idx * 2 + 1].get_xticklabels():
			tick.set_color(basepair_colors[tick._text])

		for axis in ax[idx * 2:(idx + 1) * 2]:
			axis.axvline(region_center - 0.5, color="black", linewidth=0.5)
			axis.axvline(region_center + 0.5, color="black", linewidth=0.5)
			for x in range(10, parsed_arguments.window, 10):
				axis.axvline(region_center - x - 0.5, color="black", linewidth=0.25)
				axis.axvline(region_center + x + 0.5, color="black", linewidth=0.25)

	for axis in ax:
		axis.set_xlim(xmin=region_left - 0.5, xmax=region_right + 0.5)

	if annotations:

		for i, anns in enumerate(annotations):

			ax_index = -(len(annotations)) + i

			ax_title = parsed_arguments.annotation_names.split(',')[i]

			ax[ax_index].set_title( "Annotations from " + ax_title, loc="left")
			ax[ax_index].set_xticks([])
			ax[ax_index].set_yticks([])
			ax[ax_index].axis('off')

			levels = annotation_packings[i]
			n_levels = (max(levels) + 1) if levels else 1

			# Draw each segment on its own stacking level (level 0 on top).
			for ann, level in zip(anns, levels):
				seg_left = max(ann[1], region_left)
				seg_right = min(ann[2], region_right)
				y = -level

				ax[ax_index].barh(y, seg_right - seg_left + 1, height=0.9, left=seg_left - 0.5, color="#c8c8c8", edgecolor="black", linewidth=0.5)
				ax[ax_index].text(float(seg_left + seg_right) / 2.0, y, ann[0], ha='center', va='center')

			ax[ax_index].set_ylim(-(n_levels - 1) - 0.6, 0.6)


def main():

	global parsed_arguments
	parsed_arguments = get_args()

	os.makedirs(parsed_arguments.plot_dir, exist_ok = True)

	def get_plot_filename(chrom, center):
		if parsed_arguments.out_filename:
			return "%s.%s" % (parsed_arguments.out_filename, parsed_arguments.out_format)
		return "%s_%s_%i.%s" % (parsed_arguments.prefix, chrom, center, parsed_arguments.out_format)

	if parsed_arguments.region:

		region_chrom = ':'.join(parsed_arguments.region.split(':')[:-1])

		if len(parsed_arguments.region.split(':')[-1].split('-')) == 2:

			region_left   = int(parsed_arguments.region.split(':')[-1].split('-')[0])
			region_right  = int(parsed_arguments.region.split(':')[-1].split('-')[1])
			region_center = ( region_left + region_right ) // 2

		else:

			region_center = int(parsed_arguments.region.split(':')[-1])
			region_left   = region_center - parsed_arguments.window
			region_right  = region_center + parsed_arguments.window

		plot_title = "%s:%s" % ( region_chrom, region_center )
		if parsed_arguments.ref_base and parsed_arguments.alt_base:
			plot_title += " %s>%s" % (parsed_arguments.ref_base, parsed_arguments.alt_base)

			# For variants with multiple SNVs (MNVs), keep the full base sequence for sorting
			pass

		#print(region_chrom, region_left, region_center, region_right)

		plot_region( region_chrom, region_center, region_left, region_right, plot_title )

		out_filename = get_plot_filename(region_chrom, region_center)
		plot_output_file = os.path.join(parsed_arguments.plot_dir, out_filename)
		plot.savefig( plot_output_file )
		plot.clf()
		plot.cla()
		plot.close()



	if parsed_arguments.vcf:

		vcf_columns = {}

		for line in open(parsed_arguments.vcf, 'r' ):
			line = line.rstrip('\n')

			if line[:1] == "#":
				for i,col in enumerate( line[1:].rstrip('\n').split('\t') ):
					vcf_columns[col] = i

			elif line[:1] != "#" and "CHROM" in vcf_columns and "POS" in vcf_columns:
				region_chrom  = line.split('\t')[ vcf_columns["CHROM"] ]
				region_center = int( line.split('\t')[ vcf_columns["POS"] ] )
				region_left   = region_center - parsed_arguments.window
				region_right  = region_center + parsed_arguments.window
				region_ref    = line.split('\t')[ vcf_columns["REF"] ]
				region_alt    = line.split('\t')[ vcf_columns["ALT"] ]

				plot_title = "%s:%s" % ( region_chrom, region_center )
				plot_title += " %s>%s" % (region_ref, region_alt)

				# ALT may list several alleles at multi-allelic sites (e.g. "A,C");
				# smvplot plots a single variant, so use the first allele.
				region_alt_first = region_alt.split(',')[0]

				# Always take REF/ALT from the VCF row. The CLI --ref_base/--alt_base
				# only apply to single-region mode; in VCF mode each row defines its own.
				parsed_arguments.ref_base = region_ref
				parsed_arguments.alt_base = region_alt_first

				if "VEP_Most_Severe_Consequence" in vcf_columns and line.split('\t')[ vcf_columns["VEP_Most_Severe_Consequence"] ] != '.':
					plot_title += " %s" % line.split('\t')[ vcf_columns["VEP_Most_Severe_Consequence"] ].replace("_", " ").rstrip('\n')            # .rstrip('\n') added to avoid new line in title
				if "HUGO_Symbol" in vcf_columns and line.split('\t')[ vcf_columns["HUGO_Symbol"] ] != '.':
					plot_title += " in %s" % line.split('\t')[ vcf_columns["HUGO_Symbol"] ].rstrip('\n')		# .rstrip('\n') added to avoid new line in title

				VAFs = []
				if parsed_arguments.for_gSmVs:
					VAFs = [
						line.split('\t')[ vcf_columns["Control_VAF"] ],
						line.split('\t')[ vcf_columns["Tumor_VAF"] ],
						line.split('\t')[ vcf_columns["RNA_VARIANT_AF"] ],
					]

				plot_region( region_chrom, region_center, region_left, region_right, plot_title, VAFs)
				out_filename = get_plot_filename(region_chrom, region_center)
				plot_output_file = os.path.join(parsed_arguments.plot_dir, out_filename)
				plot.savefig( plot_output_file )
				plot.clf()
				plot.cla()
				plot.close()



	if parsed_arguments.bed:

		for line in open(parsed_arguments.bed, 'r' ):

			if line[:1] != "#":

				region_chrom  = line.split('\t')[0]
				region_left   = int(line.split('\t')[1])
				region_right  = int(line.split('\t')[2])
				region_center = ( region_left + region_right ) // 2

				plot_title = "%s:%s" % ( region_chrom, region_center )

				plot_region( region_chrom, region_center, region_left, region_right, plot_title )
				out_filename = get_plot_filename(region_chrom, region_center)
				plot_output_file = os.path.join(parsed_arguments.plot_dir, out_filename)
				plot.savefig( plot_output_file )
				plot.clf()
				plot.cla()
				plot.close()

if __name__ == "__main__":
	main()