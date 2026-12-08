## INSTALLATION

To download the console-app version, use:

```bash
git clone https://github.com/nalsur-veallam/ARTEMIS.git
```

After that, enter the directory with the library

```bash
cd ARTEMIS
```

And run:

```bash
conda env create -f environment.yml
conda activate artemis
```

After this, the ARTEMIS program will be installed in your conda environment. Run

```bash
artemis -h
```

to view available modules.

To install exactly the same versions of all packages, use the lock file ([conda-lock](https://github.com/conda/conda-lock) is required) instead of `environment.yml`:

```bash
conda-lock install -n artemis conda-lock.yml
conda activate artemis
pip install --no-deps -e .
```

ARTEMIS is also available as a Docker image. The current directory is available inside the container as `/data`:

```bash
docker run --rm --user $(id -u):$(id -g) -v $PWD:/data ghcr.io/nalsur-veallam/artemis artemis -h
```
