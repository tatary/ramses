#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""余分な output_NNNNN を外して、それ以降の出力番号を詰める。

  renumber_outputs.py RUN_DIR --remove 21            # 何をするかを表示するだけ
  renumber_outputs.py RUN_DIR --remove 21 --apply    # 実行

ジョブが流れていないときに実行すること (走っているコードは出力番号を自分で数えている)。
標準ライブラリだけで動く (python 3.6 以降)。

やること (K = 外す番号、P = その直前の残す出力):
 1. output_K/stars_K.out* のイベントを output_P/stars_P.out* の末尾に足す。stars_N.out* は
    「出力 N を書いてから次の出力まで」のイベントなので、K を外すとその区間は P の続きになる。
    済んだ印として output_P/stars_merged_from_K.txt を置く (二重に足さないため)。
 2. output_K を RUN_DIR/removed_outputs/ に移す (消さない)。
 3. K より後の出力を 1 つずつ前の番号にする: ディレクトリ名、その中のファイル名
    (amr_N.out*, hydro_N.out*, ..., info_N.txt, stars_N.out*, timer_N.txt, ...)、
    amr_N.out* の中の ifout (= N+1; 9 番目のレコード)。
 4. output_restart/ と output_restart.prev/ の amr_restart.out* の ifout (次に書く出力番号) を
    外した数だけ減らす。再開したランは詰めた後の番号の続きから書く。同じ値を書いた ifout.txt
    (dump_restart が書く控え; コードは読まない) も合わせて直す。

最後の出力は外せない (restart のときに stars_restart.out* が直前の出力の stars を置き換えるので、
足したイベントが消える)。解析結果 (ハローカタログや図) の番号はこのスクリプトでは変えない。
"""
import argparse
import os
import re
import struct
import sys

IFOUT_RECORD = 9   # backup_amr: ncpu, ndim, nx ny nz, nlevelmax, ngridmax, nboundary, ngrid_current, boxlen, (noutput iout ifout)


def output_dirs(run):
    """{番号: 中身のある output_NNNNN} と、空の output_NNNNN の番号"""
    full, empty = {}, []
    for name in os.listdir(run):
        m = re.match(r'^output_(\d{5})$', name)
        if m and os.path.isdir(os.path.join(run, name)):
            if os.listdir(os.path.join(run, name)):
                full[int(m.group(1))] = name
            else:
                empty.append(int(m.group(1)))
    return full, sorted(empty)


def walk_files(top):
    for d, _, files in os.walk(top):
        for f in sorted(files):
            yield d, f


def ifout_offset(path):
    """amr ファイルの ifout の (ファイル内の位置, バイト順, noutput, iout, ifout)"""
    with open(path, 'rb') as f:
        head = f.read(4)
        if len(head) != 4:
            raise RuntimeError('%s: empty or truncated' % path)
        order = '<' if struct.unpack('<i', head)[0] == 4 else '>'
        f.seek(0)
        for i in range(1, IFOUT_RECORD + 1):
            lead = f.read(4)
            n = struct.unpack(order + 'i', lead)[0] if len(lead) == 4 else -1
            pos = f.tell()
            data = f.read(n) if 0 <= n <= 4096 else b''
            trail = f.read(4)
            if n < 0 or len(data) != n or len(trail) != 4 or struct.unpack(order + 'i', trail)[0] != n:
                raise RuntimeError('%s: record %d is broken (empty or truncated file?)' % (path, i))
        if n != 12:
            raise RuntimeError('%s: record %d has %d bytes, expected 12 (noutput, iout, ifout)' % (path, i, n))
        noutput, iout, ifout = struct.unpack(order + '3i', data)
    return pos + 8, order, noutput, iout, ifout


def set_ifout(path, new, expect=None, apply=False):
    pos, order, _, _, old = ifout_offset(path)
    if expect is not None and old != expect:
        raise RuntimeError('%s: ifout is %d, expected %d' % (path, old, expect))
    if apply and new != old:
        with open(path, 'r+b') as f:
            f.seek(pos)
            f.write(struct.pack(order + 'i', new))
        if ifout_offset(path)[4] != new:
            raise RuntimeError('%s: could not write ifout' % path)
    return old


def renamed(fname, old, new):
    """ファイル名の中の出力番号 old を new にした名前 (番号が無ければ None)"""
    m = re.match(r'^(.*_)%05d((?:\..*)?)$' % old, fname)
    return None if m is None else '%s%05d%s' % (m.group(1), new, m.group(2))


def merge_stars(run, k, p, apply):
    src_top = os.path.join(run, 'output_%05d' % k)
    dst_top = os.path.join(run, 'output_%05d' % p)
    marker = os.path.join(dst_top, 'stars_merged_from_%05d.txt' % k)
    if os.path.exists(marker):
        print('  stars: already merged (%s exists), skipped' % marker)
        return
    nfile = nline = 0
    todo = []
    for d, f in walk_files(src_top):
        if not re.match(r'^stars_%05d\.out\d+$' % k, f):
            continue
        with open(os.path.join(d, f)) as h:
            lines = h.readlines()
        header = [x for x in lines if x.startswith('#')]
        events = [x for x in lines if not x.startswith('#') and x.strip()]
        dst = os.path.join(dst_top, os.path.relpath(d, src_top), renamed(f, k, p))
        if os.path.exists(dst):
            with open(dst) as h:
                old = h.read()
            if old and not old.endswith('\n'):
                old += '\n'
        else:
            old = ''.join(header)
        todo.append((dst, old + ''.join(events)))
        nfile += 1
        nline += len(events)
    print('  stars: %d events in %d files of output_%05d -> appended to output_%05d' % (nline, nfile, k, p))
    if not apply:
        return
    for dst, text in todo:
        with open(dst + '.tmp', 'w') as h:
            h.write(text)
    for dst, _ in todo:
        os.replace(dst + '.tmp', dst)
    with open(marker, 'w') as h:
        h.write('events of output_%05d/stars_%05d.out* (%d lines, %d files) were appended by renumber_outputs.py\n'
                % (k, k, nline, nfile))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('run_dir')
    ap.add_argument('--remove', type=int, action='append', required=True, metavar='K',
                    help='output number to take out (repeat for several)')
    ap.add_argument('--apply', action='store_true', help='do it (default: only show the plan)')
    args = ap.parse_args()
    run, apply = os.path.abspath(args.run_dir), args.apply
    remove = sorted(set(args.remove))

    full, empty = output_dirs(run)
    nums = sorted(full)
    if not nums:
        sys.exit('no output_NNNNN in ' + run)
    for k in remove:
        if k not in full:
            sys.exit('output_%05d does not exist (or is empty)' % k)
        if k == nums[-1]:
            sys.exit('output_%05d is the last output: cannot be removed (see the docstring)' % k)
        if not [n for n in nums if n < k and n not in remove]:
            sys.exit('output_%05d has no earlier output to take its stars_*.out*' % k)
    if os.path.exists(os.path.join(run, 'output_restart.tmp')):
        sys.exit('output_restart.tmp exists: a restart dump was interrupted or a job is running')
    trash = os.path.join(run, 'removed_outputs')
    for k in remove:
        if os.path.exists(os.path.join(trash, 'output_%05d' % k)):
            sys.exit('%s/output_%05d already exists' % (trash, k))
    new_of = {n: n - len([k for k in remove if k < n]) for n in nums if n not in remove}

    print('%s: %s' % ('APPLY' if apply else 'DRY RUN (nothing is changed; add --apply)', run))
    print('outputs %05d - %05d (%d), remove %s' % (nums[0], nums[-1], len(nums), remove))
    if empty:
        print('note: empty directories left alone: ' + ' '.join('output_%05d' % n for n in empty))
        clash = [n for n in empty if n in new_of.values() and n not in new_of]
        if clash:
            sys.exit('empty output_%05d is in the way of the renumbering: remove it first (rmdir)' % clash[0])

    # 何かを変える前に、書き換える amr ファイルを全部検査する (途中で止まって半端な状態にしないため)
    try:
        for n in nums:
            if n in remove or new_of[n] == n:
                continue
            for d, f in walk_files(os.path.join(run, 'output_%05d' % n)):
                if re.match(r'^amr_%05d\.out\d+$' % n, f):
                    set_ifout(os.path.join(d, f), new_of[n] + 1, expect=n + 1, apply=False)
        for name in ('output_restart', 'output_restart.prev'):
            vals = set()
            for d, f in walk_files(os.path.join(run, name)):
                if re.match(r'^amr_restart\.out\d+$', f):
                    vals.add(ifout_offset(os.path.join(d, f))[4])
            if len(vals) > 1:
                raise RuntimeError('%s: amr_restart.out* disagree on ifout: %s' % (name, sorted(vals)))
            txt = os.path.join(run, name, 'ifout.txt')
            if vals and os.path.exists(txt):
                with open(txt) as h:
                    if int(h.read().split()[0]) not in vals:
                        raise RuntimeError('%s: ifout.txt differs from amr_restart.out* (%d)' % (name, vals.pop()))
    except (RuntimeError, ValueError, IndexError) as e:
        sys.exit('check failed, nothing changed: %s' % e)

    # 1, 2: stars を直前の残す出力へ足して、外す出力を removed_outputs/ へ
    for k in remove:
        p = max(n for n in new_of if n < k)
        print('remove output_%05d' % k)
        merge_stars(run, k, p, apply)
        print('  move output_%05d -> removed_outputs/output_%05d' % (k, k))
        if apply:
            os.makedirs(trash, exist_ok=True)
            os.rename(os.path.join(run, 'output_%05d' % k), os.path.join(trash, 'output_%05d' % k))

    # 3: 後ろの出力を詰める (番号の小さい方から)
    for n in nums:
        if n in remove or new_of[n] == n:
            continue
        m = new_of[n]
        src, dst = os.path.join(run, 'output_%05d' % n), os.path.join(run, 'output_%05d' % m)
        if os.path.exists(dst) and (apply or m not in remove and new_of.get(m, m) == m):
            if os.listdir(dst):
                sys.exit('%s exists and is not empty' % dst)
            if apply:
                os.rmdir(dst)
        nren = namr = 0
        for d, f in walk_files(src):
            g = renamed(f, n, m)
            if g is None:
                continue
            nren += 1
            if re.match(r'^amr_%05d\.out\d+$' % n, f):
                set_ifout(os.path.join(d, f), m + 1, expect=n + 1, apply=apply)
                namr += 1
            if apply:
                os.rename(os.path.join(d, f), os.path.join(d, g))
        print('output_%05d -> output_%05d: %d files renamed, ifout %d -> %d in %d amr files'
              % (n, m, nren, n + 1, m + 1, namr))
        if apply:
            os.rename(src, dst)

    # 4: restart の ifout
    for name in ('output_restart', 'output_restart.prev'):
        top = os.path.join(run, name)
        if not os.path.isdir(top):
            print('%s: not found' % name)
            continue
        seen = {}
        for d, f in walk_files(top):
            if not re.match(r'^amr_restart\.out\d+$', f):
                continue
            path = os.path.join(d, f)
            old = ifout_offset(path)[4]
            new = old - len([k for k in remove if k < old])
            set_ifout(path, new, apply=apply)
            seen[(old, new)] = seen.get((old, new), 0) + 1
        for (old, new), cnt in sorted(seen.items()):
            print('%s: ifout %d -> %d in %d amr_restart files (next output will be output_%05d)'
                  % (name, old, new, cnt, new))
        if not seen:
            print('%s: no amr_restart.out* found' % name)
        txt = os.path.join(top, 'ifout.txt')
        if os.path.exists(txt):
            with open(txt) as h:
                old = int(h.read().split()[0])
            new = old - len([k for k in remove if k < old])
            print('%s: ifout.txt %d -> %d' % (name, old, new))
            if apply:
                with open(txt, 'w') as h:
                    h.write('%12d\n' % new)

    print('done' if apply else 'dry run: nothing changed')


if __name__ == '__main__':
    main()
