#!/usr/bin/env python3
"""
Convert Fortran 77 fixed-form source to Fortran 90 free-form.
Usage: f77_to_f90.py infile.f > outfile.f90
"""
import sys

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

        label, is_cont, body = _parse(raw)
        stmt_body = body
        while i < len(lines):
            nxt = lines[i].rstrip('\n')
            if nxt.strip() == '' or (nxt and nxt[0] in ('c', 'C', '*', '!')):
                break
            _, nis_cont, nbody = _parse(nxt)
            if nis_cont:
                stmt_body = stmt_body.rstrip() + ' &\n     &' + nbody
                i += 1
            else:
                break
        prefix = (label + ' ') if label else ''
        out.append(prefix + stmt_body)
    return out


def _parse(raw):
    """Return (label, is_continuation, body) for a non-comment line."""
    # Tab-format extension: TAB in column 0
    if raw and raw[0] == '\t':
        rest = raw[1:]
        if rest and rest[0].isdigit() and rest[0] != '0':
            return ('', True, rest[1:])
        return ('', False, rest)
    # Standard fixed-form: cols 0-4 label, col 5 continuation, cols 6+ body
    label = raw[:5].strip() if len(raw) >= 5 else raw.strip()
    col6  = raw[5] if len(raw) > 5 else ' '
    body  = raw[6:] if len(raw) > 6 else ''
    is_cont = col6 not in (' ', '0')
    return (label, is_cont, body)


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
