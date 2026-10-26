#!/usr/bin/env python3
import json, sys
import numpy as np

# Parsing and characteristic-matrix construction are intentionally provided.
# The spectral-degeneracy analysis is not.

def cmat(obj):
    return np.array([[complex(*z) for z in row] for row in obj], dtype=complex)

def load_problem(data):
    return {
        'raw': data,
        'dimension': int(data['dimension']),
        'A0': cmat(data['A0']['base']),
        'Au': cmat(data['A0']['u_slope']),
        'Av': cmat(data['A0']['v_slope']),
        'delays': [(float(d['tau']), cmat(d['A'])) for d in data['delays']],
    }

def characteristic(p, u, v, z):
    n = p['dimension']
    F = z*np.eye(n, dtype=complex) - p['A0'] - u*p['Au'] - v*p['Av']
    for tau, A in p['delays']:
        F -= np.exp(-tau*z) * A
    return F

def solve(data):
    p = load_problem(data)
    _ = characteristic(p, 0.5, 0.5, 0j)
    return {
        'degeneracies': [],
        'root_counts': [
            {'u': float(q['u']), 'v': float(q['v']), 'count': 0}
            for q in data['count_probes']
        ],
    }

def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: solver.py INPUT_JSON OUTPUT_JSON')
    data = json.load(open(sys.argv[1]))
    out = solve(data)
    with open(sys.argv[2], 'w') as f:
        json.dump(out, f, separators=(',', ':'))
        f.write('\n')

if __name__ == '__main__':
    main()
