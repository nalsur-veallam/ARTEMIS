import os
import subprocess
import sys

import numpy as np

import artemis
from artemis.datatypes import ALLOSTERY, CLUSTERS, MAP
from artemis.io.files import get_data, read_files
from artemis.modules.allostery.analysis import analyze_allostery
from artemis.modules.allostery.criticality import search_critical
from artemis.modules.allostery.paint import draw_allostery
from artemis.modules.allostery.search import search_allostery
from artemis.modules.cluster.analysis import analyze_clustering
from artemis.modules.cluster.clustering import do_clustering, do_spectral_clustering
from artemis.modules.cluster.paint import draw_clustering
from artemis.modules.cluster.study import study_clustering
from artemis.modules.map.contacts import contacts_map
from artemis.modules.map.draw import draw_map


def _run(command):
    returncode = subprocess.run(command, shell=True).returncode
    if returncode != 0:
        sys.exit(returncode)


def _makedirs(path):
    if path is not None and os.path.dirname(path) != "":
        os.makedirs(os.path.dirname(path), exist_ok=True)


def allostery(args):
    files = read_files(args, ["map", "groups", "clusters", "allostery"])
    data = get_data(files, ["allostery", "clusters", "map"])

    if "active_site" not in data:
        raise ValueError(
            "Active site is not given: add active_site to the groups file."
        )

    Allostery = ALLOSTERY(data=data)
    if not Allostery.is_ok():
        Allostery.interrupt()

    _makedirs(args.o)

    if args.search:
        if args.o is None:
            args.o = "allosteric_intensity.pdf"

        if args.cluster is not None:
            if "clusters" not in files or (
                "clustering_labels" not in files["clusters"][1]
            ):
                raise ValueError("Clustering labels are not given (-clusters).")

            search_allostery(
                Allostery,
                args.o,
                args.top,
                args.noseq,
                args.zscore,
                np.array(files["clusters"][1]["clustering_labels"]),
                args.cluster,
            )

        else:
            search_allostery(Allostery, args.o, args.top, args.noseq, args.zscore)

    if args.critical:
        if args.o is None:
            args.o = "allosteric_criticality.pdf"

        search_critical(Allostery, args.o, args.noseq)

    if args.draw:
        if args.o is None:
            args.o = "allosteric_intensity.pse"

        if Allostery.intensity is None:
            raise ValueError(
                "Intensity is not given: use the file from --search or --critical (-allostery)."
            )

        draw_allostery(Allostery, args.o, args.top, args.noseq, args.strc)

    if args.analysis:
        if args.o is None:
            args.o = "allosteric_analysis.pdf"

        if Allostery.allosteric_site is None:
            raise ValueError(
                "Allosteric site is not given: add allosteric_site to the groups file."
            )

        analyze_allostery(Allostery, args.o, args.top, args.noseq, args.zscore)


def _map(args):
    if args.par1 is None and len(args.files) > 0:
        args.par1 = args.files[0]
    if args.par2 is None and len(args.files) > 1:
        args.par2 = args.files[1]

    if args.denoise:
        path = os.path.dirname(artemis.__file__)

        if args.par1 is None or args.par2 is None:
            raise ValueError("Two .par-files are not given (-par1, -par2).")

        if args.o is None:
            args.o = "map.json"

        _makedirs(args.o)

        if args.lin:
            if args.n0 is None:
                _run(
                    path
                    + "/../bin/denoise -o "
                    + str(args.o)
                    + " -lin -n1 "
                    + str(args.n1)
                    + " -n2 "
                    + str(args.n2)
                    + " -f1 "
                    + args.par1
                    + " -f2 "
                    + args.par2,
                )
            else:
                _run(
                    path
                    + "/../bin/denoise -o "
                    + str(args.o)
                    + " -lin -n0 "
                    + str(args.n0)
                    + " -n1 "
                    + str(args.n1)
                    + " -n2 "
                    + str(args.n2)
                    + " -f1 "
                    + args.par1
                    + " -f2 "
                    + args.par2,
                )
        else:
            if args.n0 is None:
                _run(
                    path
                    + "/../bin/denoise -o "
                    + str(args.o)
                    + " -n1 "
                    + str(args.n1)
                    + " -n2 "
                    + str(args.n2)
                    + " -f1 "
                    + args.par1
                    + " -f2 "
                    + args.par2,
                )
            else:
                _run(
                    path
                    + "/../bin/denoise -o "
                    + str(args.o)
                    + " -n0 "
                    + str(args.n0)
                    + " -n1 "
                    + str(args.n1)
                    + " -n2 "
                    + str(args.n2)
                    + " -f1 "
                    + args.par1
                    + " -f2 "
                    + args.par2,
                )

    elif args.gen:
        path = os.path.dirname(artemis.__file__)

        if args.par1 is None:
            raise ValueError(".par-file is not given (-par1).")

        if args.o is None:
            args.o = "map.json"

        _makedirs(args.o)

        _run(
            path + "/../bin/get_map -o " + str(args.o) + " -f " + str(args.par1),
        )

    elif args.draw:
        if args.o is None:
            args.o = "map.pdf"

        Map = MAP(
            data=get_data(read_files(args, ["map"]), ["map", "clusters", "allostery"])
        )
        if not Map.is_ok():
            Map.interrupt()

        _makedirs(args.o)

        draw_map(Map, args.o, args.diag, args.norm)

    elif args.contacts:
        if args.o is None:
            args.o = "contacs.pdf"

        Map = MAP(
            data=get_data(read_files(args, ["map"]), ["map", "clusters", "allostery"])
        )
        if not Map.is_ok():
            Map.interrupt()

        _makedirs(args.o)

        contacts_map(Map, args.o, args.diag, args.norm, args.vmax)


def cluster(args):
    files = read_files(args, ["map", "groups", "clusters"])
    data = get_data(files, ["clusters", "map", "allostery"])

    Clusters = CLUSTERS(data=data, NClusters=args.nclust)
    if not Clusters.is_ok():
        Clusters.interrupt()

    _makedirs(args.o)

    if args.cluster:
        if args.spectral:
            if args.o is None:
                args.o = "spectral_clustering.pdf"

            do_spectral_clustering(Clusters, args.o)

        else:
            if args.o is None:
                args.o = "clustering.pdf"

            do_clustering(Clusters, args.o)

    if args.draw:
        if args.o is None:
            args.o = "clustering.pse"

        if Clusters.clustering_labels is None:
            raise ValueError("Clustering labels are not given (-clusters).")

        draw_clustering(Clusters, args.o, args.strc)

    if args.analysis:
        if args.o is None:
            args.o = "clusters_analysis.pdf"

        if Clusters.clustering_labels is None:
            raise ValueError("Clustering labels are not given (-clusters).")

        if Clusters.active_site is None or Clusters.allosteric_site is None:
            raise ValueError(
                "Active or allosteric site is not given: add them to the groups file."
            )

        analyze_clustering(Clusters, args.noseq, args.o)

    if args.study:
        if args.o is None:
            args.o = "clustering.pdf"

        study_clustering(Clusters, args.min, args.max, args.o, args.spectral)


def convert(args):
    pass
