#!/usr/bin/env python3
"""
Convert Fortran 77 fixed-form source to Fortran 90 free-form.
Usage: f77_to_f90.py infile.f > outfile.f90
"""
import sys
import re

def convert(lines):
    out = []
    i = 0
    while i < len(lines):
        raw = lines[i].rstrip('\n')
        i += 1

        # Blank line
        if raw.strip() == '':
            out.append('')
            continue

        # Comment line (column 1 is c/C/*/!)
        if raw and raw[0] in ('c', 'C', '*', '!'):
            # Keep ! comments as-is, convert others
            comment_text = raw[1:] if len(raw) > 1 else ''
            out.append('!' + comment_text)
            continue

        # Continuation line: non-blank/non-zero in column 6 (0-indexed: col 5)
        # handled below in the accumulation loop

        # Normal statement line: columns 0-4 are label/blank, col 5 is blank/0
        label = raw[:5].strip()
        col6  = raw[5] if len(raw) > 5 else ' '
        body  = raw[6:] if len(raw) > 6 else ''

        # Collect all continuations for this statement
        stmt_body = body

        while i < len(lines):
            nxt = lines[i].rstrip('\n')
            # blank or comment: skip ahead but keep
            if nxt.strip() == '':
                break
            if nxt and nxt[0] in ('c', 'C', '*', '!'):
                break
            ncol6 = nxt[5] if len(nxt) > 5 else ' '
            if ncol6 not in (' ', '0'):
                # continuation
                cont_body = nxt[6:] if len(nxt) > 6 else ''
                stmt_body = stmt_body.rstrip() + ' &\n     &' + cont_body
                i += 1
            else:
                break

        prefix = (label + ' ') if label else ''
        out.append(prefix + stmt_body)

    return out


def main():
    if len(sys.argv) < 2:
        print('Usage: f77_to_f90.py input.f', file=sys.stderr)
        sys.exit(1)
    with open(sys.argv[1]) as fh:
        lines = fh.readlines()
    converted = convert(lines)
    print('\n'.join(converted))


if __name__ == '__main__':
    main()
