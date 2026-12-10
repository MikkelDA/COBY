__version__="1.0.17"

major_changes = [
]

minor_changes = [
]

bug_fixes = [
    "Issue #43.1: Solvent neutralization now adds extra ions if needed in order to neutralize the solvent box.",
    [
        "e.g. if the total charge is -1 after the standard neutralization, but the only used ions are CA (+2) and CL (-1), then it will add one extra CL and one extra CA to reach a total charge of 0.",
    ],
    "Issue #43.2: Particles present at the negative-coordinate solvent surface are now properly counted as a part of the solvent box if the solvent surface is the same as the system box surface.",
    "Fixed incorrect values being calculated and shown for the 'extra_info' details for solvations.",
    "Fixed non-free volume being calculated using twice the protein volume instead of the solvent volume.",
]

documentation_changes = [
]

tutorial_changes = [
]

other_changes = [
]

def version_change_writer(iterable, recursion_depth = 0):
    list_of_strings = []
    for i in iterable:
        if type(i) == str:
            ### Headers
            if recursion_depth == 0:
                list_of_strings.append(i)
            ### Changes. -1 to have no spaces for first recursion. Two spaces "  " to fit with GitHub list formatting.
            else:
                list_of_strings.append("  " * (recursion_depth - 1) + "-" + " " + i)

        elif type(i) in [list, tuple]:
            list_of_strings.extend(version_change_writer(i, recursion_depth + 1))
    return list_of_strings

### Extra empty "" is to add a blank line between sections
all_changes = []
if len(major_changes) > 0:
    all_changes += ["Major changes:", major_changes, ""]

if len(minor_changes) > 0:
    all_changes += ["Minor changes:", minor_changes, ""]

if len(bug_fixes) > 0:
    all_changes += ["Bug fixing:", bug_fixes, ""]

if len(documentation_changes) > 0:
    all_changes += ["Documentation changes:", documentation_changes, ""]

if len(tutorial_changes) > 0:
    all_changes += ["Tutorial changes:", tutorial_changes, ""]

if len(other_changes) > 0:
    all_changes += ["Other changes:", other_changes, ""]

if len(all_changes) > 0:
    all_changes = all_changes[:-1] # Removes the last ""

version_changes_list = version_change_writer(all_changes)
__version_changes__ = "\n".join(version_changes_list)
__changes__         = __version_changes__
__changelog__       = __version_changes__
