import json, re, sys
txt = open(sys.argv[1]).read()
for m in re.finditer(r'== out/(\S+\.json)', txt):
    name = m.group(1); start = txt.index('{', m.end())
    obj, _ = json.JSONDecoder().raw_decode(txt[start:])
    json.dump(obj, open(name, 'w'), indent=1)
    print('wrote', name)
    for mm, res in obj.get('results', {}).items():
        print(' ', mm, 'D', res['D'], 'gr_res', '%.1e' % res['gr_residual_rel'], {k: v for k, v in res.items() if k.startswith('B0') or k.startswith('D_')})
        for c in ('rigid', 'kerr1', 'J2', 'J4', 'J4k1', 'J4k3'):
            if c in res:
                r = res[c]
                print('    ', c, ['%.10f' % x for x in r['domega']], {k: ('%.2e' % v) for k, v in r.items() if isinstance(v, float)})
    if 'results' not in obj:
        print(json.dumps(obj))
