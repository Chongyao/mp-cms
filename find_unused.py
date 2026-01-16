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

# All files in target directories
all_files = []
for d in target_dirs:
    for r, ds, fs in os.walk(os.path.join(root_dir, d)):
        for f in fs:
            if f.endswith(('.h', '.hpp', '.cpp', '.cc', '.c', '.h', '.hxx', '.f90')):
                all_files.append(os.path.relpath(os.path.join(r, f), root_dir))

# All files in the project to resolve includes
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
    # Try relative to current file
    curr_dir = os.path.dirname(current_file)
    cand1 = os.path.normpath(os.path.join(curr_dir, include_path))
    if cand1 in project_files:
        return cand1
    
    # Try relative to src
    cand2 = os.path.normpath(os.path.join("src", include_path))
    if cand2 in project_files:
        return cand2
        
    # Try direct
    if include_path in project_files:
        return include_path
        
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
        
    content = project_files[curr]
    includes = include_regex.findall(content)
    for inc in includes:
        resolved = resolve_include(curr, inc)
        if resolved and resolved not in reachable:
            to_visit.append(resolved)

# Now, if a header is reachable, its corresponding source file might be used.
# But only if it's actually compiled. 
# Looking at CMakeLists.txt, only src/fem and src/eigen_solver (and tools) are compiled.
# Let's check which dirs are compiled based on CMakeLists.txt (simplified).
compiled_dirs = ["src/fem", "src/eigen_solver", "src/tools"]

# Wait, if a .cpp file is not compiled but its .h is included, the .cpp is still unused.
# If a .cpp file IS compiled, but none of its functions are called, it's still "used" by the build system.
# But the user wants to know what to DELETE.

# Let's expand reachable to include .cpp files for reachable .h files IF they exist.
new_reachable = set(reachable)
for r in reachable:
    if r.endswith(('.h', '.hpp', '.hxx')):
        base = os.path.splitext(r)[0]
        for ext in ['.cpp', '.cc', '.c']:
            cpp_path = base + ext
            if cpp_path in project_files:
                # If it's in a compiled dir, it's definitely "used" if the header is used.
                # If it's NOT in a compiled dir, it might still be included (unlikely but possible).
                # To be safe, let's see if the .cpp itself is ever included.
                new_reachable.add(cpp_path)

# Actually, let's also check if any .cpp is included directly.
# My loop already handles this.

# Now, files in target_dirs that are NOT in new_reachable are candidates for deletion.
unused = []
for f in all_files:
    if f not in new_reachable:
        unused.append(f)

for f in sorted(unused):
    print(f)
