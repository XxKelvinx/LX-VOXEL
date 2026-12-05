"""Give the out-of-line inline/template functions of one ISA object (COFF, MinGW) their own names.

    python lx_isolate_isa.py OBJDUMP OBJCOPY IN.obj OUT.obj SUFFIX

Header functions that are not inlined are emitted as COMDAT sections (.text$<name>) in every object that uses them, and
the linker keeps one copy for the whole program. With an SSE4.1 object and an AVX2 object built from the same source,
that one copy is the SSE4.1 one (first in link order), so the AVX2 entry runs SSE4.1 code for exactly those functions
(DCT, TCQ, TNS fit, ...). This renames, in the AVX2 object only, every global function symbol defined in such a COMDAT
text section and the section itself (plus its .xdata/.pdata/.debug_frame companions) by appending SUFFIX. The AVX2
objects then share their own copies among themselves; data (static locals, thread_locals, vtables, typeinfo) is not
touched and stays one instance for the whole program.
"""
import re
import subprocess
import sys

objdump, objcopy, src, dst, suffix = sys.argv[1:6]
tab = subprocess.run([objdump, "-t", src], capture_output=True, text=True, check=True).stdout
sym_re = re.compile(r"^\[\s*\d+\]\(sec\s+(-?\d+)\)\(fl 0x[0-9a-f]+\)\(ty\s+([0-9a-f]+)\)\(scl\s+(\d+)\) \(nx \d+\) 0x[0-9a-f]+ (\S+)$")
sections = {}      # section number -> section name (from the section symbols, storage class 3)
globals_ = []      # (section number, name) of external symbols
for line in tab.splitlines():
    m = sym_re.match(line.strip())
    if not m: continue
    sec, ty, scl, name = int(m.group(1)), m.group(2), int(m.group(3)), m.group(4)
    if scl == 3 and name.startswith("."): sections.setdefault(sec, name)
    elif scl == 2 and sec > 0: globals_.append((sec, ty, name))
text_secs = {sec: nm[len(".text$"):] for sec, nm in sections.items() if nm.startswith(".text$")}
all_names = set(sections.values())
args, n_sym, n_sec = [], 0, 0
for sec, ty, name in globals_:
    if sec in text_secs and ty == "20":
        args.append(f"--redefine-sym={name}={name}{suffix}"); n_sym += 1
for key in set(text_secs.values()):
    for pre in (".text$", ".xdata$", ".pdata$", ".debug_frame$", ".rdata$"):
        if pre + key in all_names:   # the section and its section symbol (= COMDAT key of the companions)
            args.append(f"--rename-section={pre}{key}={pre}{key}{suffix}")
            args.append(f"--redefine-sym={pre}{key}={pre}{key}{suffix}"); n_sec += 1
rsp = dst + ".rsp"
with open(rsp, "w") as f:
    f.write("\n".join(args) + "\n")
subprocess.run([objcopy, "@" + rsp, src, dst], check=True)
print(f"lx_isolate_isa: {n_sym} functions, {n_sec} sections renamed in {src.split('/')[-1]}")
