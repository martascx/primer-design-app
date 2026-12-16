# Copyright (c) 2006, 2007 Andreas Untergasser and Harm Nijveen
# Copyright (C) 2014-2026 Ben Pruitt & Nick Conway; 2014-2018 Wyss Institute
# Copyright (C) 2023-2026 Alberto Pessoa <pessoa.am@gmail.com>
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# See COPYING-GPL3 for the full GPLv3 license.

"""Shiny presentation helpers.
~~~~~~~~~~~~~~~~~~~~~~~~~~~

HTML/colour helpers shared by the app pages: fasta highlighting and the
ASCII drawings of primer secondary structures. Based on Primer3 and Primer3Plus output formatting.
"""

COLORS = {'LEFT': '#8383FC', 'INTERNAL': '#DE83FC', 'RIGHT': '#FCFC83', 'EXCLUDED_REGION': '#FB6A6A', 'TARGET': '#0DF20D', 'INCLUDED_REGION': '#83FCFC', 'VARIANT': "#A99FA0FF"}

def wrap_fasta_html(sequence_str, left_start=None, left_len=None, right_start=None, right_len=None, 
                     internal_start=None, internal_len=None, excluded_region=None, target=None, included_region=None, variant=None):
    """
    Highlight FASTA sequence with support for all primer3 regions.
    
    Parameters:
    - sequence_str: DNA sequence string
    - left_start, left_len: Left primer position and length
    - right_start, right_len: Right primer position and length
    - internal_start, internal_len: Internal oligo position and length
    - excluded_region: List of [start, length] for excluded regions
    - target: List of [start, length] for target regions
    - included_region: List of [start, length] for included regions
    - variant: Coordinates of start poisition of variant in exon
    
    Returns HTML string with colored spans for each region.
    """
    def non_intersecting_parts(ranges, ref):
        non_intersecting = []
        label, start, end = ref
        for _, r_start, r_end in ranges:
            if r_end >= start and r_start <= end:
                if r_start > start:
                    non_intersecting.append((label, start, r_start - 1))
                start = r_end + 1
        if end >= start:
            non_intersecting.append((label, start, end))
        return non_intersecting

    def remove_overlap(ranges):
        ranges.sort(key=lambda x: x[1])
        merged = [ranges[0]]
        for current in ranges[1:]:
            previous = merged[-1]
            if current[1] <= previous[2]:
                merged[-1] = (previous[0], previous[1], max(previous[2], current[2]))
            else:
                merged.append(current)
        return merged

    ranges = []
    io_range = None
    p_ranges = []
    e_ranges = []
    t_ranges = []
    range_gaps = []
    block_coords = []
    
    # Build primer ranges
    if left_start is not None and left_len is not None:
        p_ranges.append(('LEFT', left_start - 1, left_start + left_len - 2))
    if internal_start is not None and internal_len is not None:
        io_range = ('INTERNAL', internal_start - 1, internal_start + internal_len - 2)
    if right_start is not None and right_len is not None:
        p_ranges.append(('RIGHT', right_start - right_len, right_start - 1))

    # Build excluded region ranges
    if excluded_region is not None:
        for start, length in excluded_region:
            e_ranges.append(('EXCLUDED_REGION', start - 1, start + length - 2))
        e_ranges = remove_overlap(e_ranges)
        ranges += e_ranges
    # Build target ranges
    if target is not None:
        for start, length in target:
            t_ranges.append(('TARGET', start - 1, start + length - 2))
        t_ranges = remove_overlap(t_ranges)
        if variant is not None:
            v_ranges = []
            variant_start=variant[0]
            variant_end=variant[1]
            if variant_end is not None:
                length=variant_end-variant_start + 1
                v_ranges.append(('VARIANT', start -1 + variant_start - 1, start -1 + variant_start + length - 2))
            else:
                v_ranges.append(('VARIANT', start -1 + variant_start - 1, start -1 + variant_start + 1 - 2))
            v_ranges = remove_overlap(v_ranges)

            # remove variant overlap from target so target is split around it
            new_t_ranges = []
            for t_range in t_ranges:
                new_t_ranges += non_intersecting_parts(v_ranges, t_range)
            t_ranges = new_t_ranges
            ranges += v_ranges
        ranges += t_ranges
        if io_range is not None:
            p_ranges += non_intersecting_parts(t_ranges, io_range)
    elif io_range is not None:
        p_ranges.append(io_range)

    # Compute range gaps
    if excluded_region is not None or target is not None:
        range_gaps = remove_overlap(e_ranges + t_ranges)

    # Add primer ranges handling gaps
    for p_range in p_ranges:
        if len(range_gaps) > 0:
            ranges += non_intersecting_parts(range_gaps, p_range)
        else:
            ranges += [p_range]

    # Build included region ranges
    if included_region is not None:
        for start, length in included_region:
            ir_start = start - 1
            ir_end = start + length - 2
            i_range = ('INCLUDED_REGION', ir_start, ir_end)
            range_gaps = remove_overlap(ranges)
            ranges += non_intersecting_parts(range_gaps, i_range)
            break

    # Create block coordinates
    for label, start, end in ranges:
        block_coords.append((label, start, end))

    # Format sequence with highlights
    formatted_seq = ''
    c = 0
    close = False
    block_coords = sorted(block_coords, key=lambda x: x[1])

    for i, char in enumerate(sequence_str):
        if c < len(block_coords):
            label, block_start, block_end = block_coords[c]
            if i == block_start:
                formatted_seq += f'<span style="color:black; background-color: {COLORS[label]}">'
                close = True
            formatted_seq += char
            if i == block_end and close:
                formatted_seq += "</span>"
                c += 1
                close = False
        else:
            formatted_seq += char
    
    return f'<span style="font-family: monospace, \'Courier New\';">{formatted_seq}</span>'


def draw_hairpin(input_lines_str):
    '''Convert libprimer3 hairpin ASCII to original primer3 formatted output.
    
    Args:
        input_lines_str: String containing 2 lines [SEQ line, STR line] from libprimer3 output
        
    Returns:
        Formatted hairpin structure with Unicode box-drawing characters:
        5' [left_arm]┐
           [pipes]│
        3' [right_arm]┘
        
    Raises:
        ValueError: If input format is invalid
    '''

    input_lines = input_lines_str.splitlines()

    if not input_lines or len(input_lines) < 2:
        return None
    
    seq_line = input_lines[0]
    str_line = input_lines[1]
    
    if not seq_line.startswith("SEQ\t") or not str_line.startswith("STR\t"):
        return None
    
    ascii_row = seq_line[4:].strip()
    sequence = str_line[4:].strip()
    
    if not ascii_row or not sequence or len(ascii_row) != len(sequence):
        return None
    
    # Find stem boundaries: rightmost '/' and leftmost '\'
    ret_last_l = -1
    ret_first_r = -1
    for i in range(len(ascii_row)):
        if ascii_row[i] == '/':
            ret_last_l = i
        if ret_first_r == -1 and ascii_row[i] == '\\':
            ret_first_r = i
    
    if ret_last_l < 0 or ret_first_r < 0 or ret_first_r <= ret_last_l:
        return None
    
    # Parity logic determines stem endpoints
    ret_center = ret_first_r - ret_last_l
    
    if ret_center % 2 == 0:  # Even distance
        ret_left_end = ret_last_l + (ret_first_r - ret_last_l) // 2 - 1
        ret_center_char = sequence[ret_left_end + 1] if ret_left_end + 1 < len(sequence) else '|'
        ret_right_start = ret_left_end + 2
    else:  # Odd distance
        ret_left_end = ret_last_l + (ret_first_r - ret_last_l - 1) // 2
        # For odd stems, always use pipe for center (visual alignment), not actual nucleotide
        ret_center_char = '|'
        ret_right_start = ret_left_end + 1
    
    # Calculate arm lengths
    ret_left_len = ret_left_end + 1
    ret_right_len = len(sequence) - ret_right_start
    
    # Spacing from arm length difference, not slash counts
    ret_add_sp_l = 0
    ret_add_sp_r = 0
    if ret_left_len > ret_right_len:
        ret_add_sp_r = ret_left_len - ret_right_len + 1
    elif ret_right_len > ret_left_len:
        ret_add_sp_l = ret_right_len - ret_left_len
    
    # Build 3 output lines
    top = ' ' * ret_add_sp_l + "5' " + sequence[:ret_left_end + 1] + "┐"
    
    mid = "   " + ' ' * ret_add_sp_l  # 3-space baseline + alignment
    for i in range(ret_left_end + 1):
        mid += '|' if ascii_row[i] == '/' else ' '
    mid += '│' if ret_center_char == '|' else ret_center_char  # U+2502 or base
    
    right_arm = sequence[ret_right_start:][::-1] if ret_right_start < len(sequence) else ""
    bot = ' ' * (ret_add_sp_r - 1 if ret_add_sp_r > 0 else 0) + "3' " + right_arm + "┘"
    
    output = top + "\n" + mid + "\n" + bot
    return output + "\n"


def draw_dimer(input_lines_str):
    '''Convert libprimer3 dimer ASCII to original primer3 formatted output.
    
    Args:
        input_lines_str: String containing 4 lines [SEQ s1_align, SEQ s1_paired, STR s2_paired, STR s2_align]
        
    Returns:
        Formatted dimer structure:
        [leading]5' [seq1] 3'
        [leading][pairing with | for pairs]
        [leading]3' [seq2] 5'
        
    Raises:
        ValueError: If input format is invalid
    '''
    input_lines = input_lines_str.splitlines()
    
    if not input_lines or len(input_lines) < 4:
        return None
    
    # Parse 4 duplex lines (preserve alignment spaces - critical)
    if (not input_lines[0].startswith("SEQ\t") or
        not input_lines[1].startswith("SEQ\t") or
        not input_lines[2].startswith("STR\t") or
        not input_lines[3].startswith("STR\t")):
        return None
    
    duplex_0 = input_lines[0][4:]
    duplex_1 = input_lines[1][4:]
    duplex_2 = input_lines[2][4:]
    duplex_3 = input_lines[3][4:]
    
    # Pad to max length
    max_len = max(len(duplex_0), len(duplex_1), len(duplex_2), len(duplex_3))
    d0 = duplex_0.ljust(max_len)
    d1 = duplex_1.ljust(max_len)
    d2 = duplex_2.ljust(max_len)
    d3 = duplex_3.ljust(max_len)
    
    # Extract bases column-by-column
    all_bases = []
    first_s1_pos = -1
    first_s2_pos = -1
    first_any = -1
    
    for i in range(max_len):
        # Get character at position or space
        c0_ch = d0[i] if i < len(d0) else ' '
        c1_ch = d1[i] if i < len(d1) else ' '
        c2_ch = d2[i] if i < len(d2) else ' '
        c3_ch = d3[i] if i < len(d3) else ' '
        
        # Prefer paired bases (d1, d2) else alignment (d0, d3)
        s1 = None
        s2 = None
        s1_dash = False
        s2_dash = False
        pair = ' '
        
        if c1_ch in 'ATCG':
            s1 = c1_ch
            pair = '|' if c2_ch in 'ATCG' else ' '
        elif c0_ch in 'ATCG':
            s1 = c0_ch
        elif c0_ch == '-':
            s1_dash = True
        
        if c2_ch in 'ATCG':
            s2 = c2_ch
            if pair == ' ':
                pair = '|' if c1_ch in 'ATCG' else ' '
        elif c3_ch in 'ATCG':
            s2 = c3_ch
        elif c3_ch == '-':
            s2_dash = True
        
        # Track first base positions
        if s1 and first_s1_pos == -1:
            first_s1_pos = i
        if s2 and first_s2_pos == -1:
            first_s2_pos = i
        if (s1 or s2) and first_any == -1:
            first_any = i
        
        if s1 or s2 or s1_dash or s2_dash:
            all_bases.append((i, s1, s2, s1_dash, s2_dash, pair))
    
    # Build sequences from first positions
    s1_chars = []
    s2_chars = []
    pairs = []
    for pos, s1, s2, s1_dash, s2_dash, pair in all_bases:
        if pos >= first_s1_pos:
            if s1:
                s1_chars.append(s1)
            elif s1_dash:
                s1_chars.append('-')
            else:
                s1_chars.append(' ')
        
        if pos >= first_s2_pos:
            if s2:
                s2_chars.append(s2)
            elif s2_dash:
                s2_chars.append('-')
            else:
                s2_chars.append(' ')
        
        pairs.append(pair)
    
    # Strip trailing spaces and dashes
    s1_clean = ''.join(s1_chars).rstrip(' -')
    s2_clean = ''.join(s2_chars).rstrip(' -')
    
    # Pairing line from first_s1_pos onward
    pair_offset = first_s1_pos - first_any
    pair_str = (''.join(pairs[pair_offset:]).rstrip() if pair_offset >= 0 
                else ''.join(pairs).rstrip())
    
    # Calculate leading spaces for alignment
    top_spaces = first_s1_pos if first_s1_pos >= 0 else 0
    bot_spaces = ((first_s2_pos - first_s1_pos) if first_s2_pos > first_s1_pos 
                  else 0)
    
    # Build 3 output lines
    top = ' ' * top_spaces + "5' " + s1_clean + " 3'"
    mid = ' ' * (top_spaces + 3) + pair_str
    bot = ' ' * bot_spaces + "3' " + s2_clean + " 5'"
    
    output = top + "\n" + mid + "\n" + bot
    return output + "\n"
