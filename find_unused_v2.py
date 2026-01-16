import os
import re

root_dir = "/home/zcy/workspace/projects/mp-cms"
entry_points = [
    "apps/cms_pd_all_in_one.cpp",
    "apps/cms_local_update.cpp",
    "apps/cms_get_partition.cpp",
    "apps/cms_generate_matrix_pencil.cpp",
    "tests/test_stks_benchmark.cpp"
]

target_dirs = [
    "src/SQP",
    "src/common-energy",
    "src/hjlib",
    "src/mass-spring",
    "src/transform",
    "src/fem",
    "src/simulator"
]

project_files = {} # path -> content
for r, ds, fs in os.walk(root_dir):
    for f in fs:
        if f.endswith(('.h', '.hpp', '.cpp', '.cc', '.c', '.h', '.hxx', '.f90')):
            full_path = os.path.join(r, f)
            rel_path = os.path.relpath(full_path, root_dir)
            try:
                with open(full_path, 'r', errors='ignore') as f_in:
                    project_files[rel_path] = f_in.read()
            except:
                pass

def resolve_include(current_file, include_path):
    curr_dir = os.path.dirname(current_file)
    # 1. Relative to current file
    cand1 = os.path.normpath(os.path.join(curr_dir, include_path))
    if cand1 in project_files:
        return cand1
    # 2. Relative to src
    cand2 = os.path.normpath(os.path.join("src", include_path))
    if cand2 in project_files:
        return cand2
    # 3. Direct (as relative to root)
    cand3 = os.path.normpath(include_path)
    if cand3 in project_files:
        return cand3
    return None

include_regex = re.compile(r'#include\s+["<]([^">]+)[">]')

reachable = set()
to_visit = [os.path.normpath(e) for e in entry_points]

while to_visit:
    curr = to_visit.pop()
    if curr in reachable:
        continue
    reachable.add(curr)
    
    if curr not in project_files:
        continue
        
    # Find includes in this file
    content = project_files[curr]
    includes = include_regex.findall(content)
    for inc in includes:
        resolved = resolve_include(curr, inc)
        if resolved and resolved not in reachable:
            to_visit.append(resolved)
            
    # If this is a header, its partner source file is also part of the dependency graph
    if curr.endswith(('.h', '.hpp', '.hxx')):
        base = os.path.splitext(curr)[0]
        for ext in ['.cpp', '.cc', '.c']:
            source_path = base + ext
            if source_path in project_files and source_path not in reachable:
                to_visit.append(source_path)

# Also consider files explicitly GLOBbed in used libraries
# The main CMakeLists.txt GLOBs src/fem/*.cpp and src/eigen_solver/*.cpp
# If the entry point uses the 'fem' library, then all src/fem/*.cpp are reachable.
# Same for 'eigen_solver'.

# In our case, entry points use 'eigen_solver' and 'fem' and 'tools'.
used_libs = ['fem', 'eigen_solver', 'tools']
for lib in used_libs:
    lib_dir = os.path.join("src", lib)
    for rel_path in project_files:
        if rel_path.startswith(lib_dir) and rel_path.endswith(('.cpp', '.cc')):
            if rel_path not in reachable:
                to_visit.append(rel_path)
# Run the loop again to catch includes from these GLOBbed files
while to_visit:
    curr = to_visit.pop()
    if curr in reachable:
        continue
    reachable.add(curr)
    if curr not in project_files: continue
    content = project_files[curr]
    includes = include_regex.findall(content)
    for inc in includes:
        resolved = resolve_include(curr, inc)
        if resolved and resolved not in reachable:
            to_visit.append(resolved)
    if curr.endswith(('.h', '.hpp', '.hxx')):
        base = os.path.splitext(curr)[0]
        for ext in ['.cpp', '.cc', '.c']:
            source_path = base + ext
            if source_path in project_files and source_path not in reachable:
                to_visit.append(source_path)

# Identify unused files in target directories
all_target_files = []
for d in target_dirs:
    for r, ds, fs in os.walk(os.path.join(root_dir, d)):
        for f in fs:
            if f.endswith(('.h', '.hpp', '.cpp', '.cc', '.c', '.h', '.hxx', '.f90')):
                all_target_files.append(os.path.relpath(os.path.join(r, f), root_dir))

unused = [f for f in all_target_files if f not in reachable]
for f in sorted(unused):
    print(f)
