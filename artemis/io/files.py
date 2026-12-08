import json

MAP_KEYS = ["ftype", "NResidues", "map", "names", "real_numbers"]
GROUP_KEYS = ["active_site", "allosteric_site", "reference_group", "restriction_group"]
KEYS = {
    "map": MAP_KEYS,
    "groups": GROUP_KEYS,
    "allostery": MAP_KEYS + ["active_site", "allosteric_site", "intensity"],
    "clusters": MAP_KEYS + GROUP_KEYS + ["NClusters", "clustering_labels"],
}


def read_file(path):
    try:
        with open(path) as json_file:
            data = json.load(json_file)
    except Exception as error:
        raise ValueError(f"Can't read data from file {path}: {error}")

    if not isinstance(data, dict):
        raise ValueError(f"File {path} is not an ARTEMIS file.")

    if "ftype" in data:
        ftype = data["ftype"]
    elif "intensity" in data:
        ftype = "allostery"
    elif "clustering_labels" in data:
        ftype = "clusters"
    elif "map" in data:
        ftype = "map"
    else:
        ftype = "groups"

    if ftype not in KEYS:
        raise ValueError(f"File {path} has unknown ftype '{ftype}'.")

    if ftype != "groups":
        for key in MAP_KEYS[1:]:
            if key not in data:
                raise ValueError(f"Can't get data from file {path} by '{key}' key.")

    for key in GROUP_KEYS:
        if key in data and (
            not isinstance(data[key], list)
            or len(data[key]) == 0
            or not all(isinstance(resid, int) for resid in data[key])
        ):
            raise ValueError(
                f"Incorrect '{key}' in file {path}: expected a list of residue numbers."
            )

    if ftype == "groups":
        groups = [f"{key}: {len(data[key])}" for key in GROUP_KEYS if key in data]
        print(f"Groups file: {path} ({', '.join(groups) or 'no groups'})")
    else:
        print(f"{ftype.capitalize()} file: {path} ({data['NResidues']} residues)")

    unknown = [key for key in data if key not in KEYS[ftype]]
    if len(unknown) > 0:
        print(f"Warning: keys {', '.join(unknown)} in file {path} are not used.")

    return ftype, data


def read_files(args, ftypes):
    files = {}

    for ftype in ftypes:
        path = getattr(args, ftype)
        if path is not None:
            file_ftype, data = read_file(path)
            if file_ftype != ftype:
                raise ValueError(f"File {path} is a {file_ftype} file, not {ftype}.")
            files[ftype] = (path, data)

    for path in args.files:
        ftype, data = read_file(path)
        if ftype not in files:
            files[ftype] = (path, data)
        elif getattr(args, ftype, None) is not None:
            print(f"Warning: file {path} is not used, {ftype} file is set by -{ftype}.")
        else:
            raise ValueError(f"Two {ftype} files are given: {files[ftype][0]}, {path}.")

    return files


def get_data(files, ftypes):
    ftypes = [ftype for ftype in ftypes if ftype in files]
    if len(ftypes) == 0:
        raise ValueError("Map file is not given (-map).")

    path, data = files[ftypes[0]]
    if ftypes[0] != "map" and "map" in files:
        print(f"Warning: file {files['map'][0]} is not used, map is taken from {path}.")

    if "groups" in files:
        groups_path, groups = files["groups"]
        for key in GROUP_KEYS:
            if key in groups:
                if key in data and data[key] != groups[key]:
                    print(
                        f"Warning: {key} from {groups_path} replaces {key} from {path}."
                    )
                data[key] = groups[key]

    return data
