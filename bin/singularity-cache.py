#!/usr/bin/env python3
"""Check or stage the Singularity images used by this checkout."""

import argparse
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
from tempfile import TemporaryDirectory


def module_images():
    modules = Path(__file__).resolve().parents[1] / "modules" / "local"
    images = set()
    for path in sorted(modules.rglob("main.nf")):
        for number, line in enumerate(path.read_text().splitlines(), 1):
            if not re.match(r"^\s*container\b", line):
                continue
            if line.strip() == "container { image }":
                manifest = path.with_name("containers.json")
                choices = json.loads(manifest.read_text())
                if not isinstance(choices, dict) or not choices or any(
                    not isinstance(image, str) or not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._/:@-]*", image)
                    or "://" in image for image in choices.values()
                ):
                    raise ValueError(f"Expected literal OCI container images in {manifest}")
                images.update(choices.values())
                continue
            match = re.fullmatch(
                r"""\s*container\s+(['"])(?:docker://)?([a-zA-Z0-9][a-zA-Z0-9._/:@-]*)\1\s*(?://.*)?""",
                line,
            )
            if not match or "://" in match[2]:
                raise ValueError(f"Expected a literal OCI container image at {path}:{number}")
            images.add(match[2])
    if not images:
        raise ValueError(f"No container images found in {modules}")
    return sorted(images)


def cache_name(image):
    # Match the filenames produced by Nextflow's SingularityCache.simpleName.
    extension = ".img"
    if ".sif:" in image:
        image = image.replace(".sif:", "-")
        extension = ".sif"
    elif image.endswith(".sif"):
        image = image[:-4]
        extension = ".sif"
    return image.replace("/", "-").replace(":", "-") + extension


def image_exists(path):
    try:
        info = path.stat()
    except FileNotFoundError:
        return False
    return stat.S_ISREG(info.st_mode) and info.st_size > 0


def stage_images(images, cache_dir, pull_dir):
    pull_dir.mkdir(parents=True, exist_ok=True)
    failures = 0
    with TemporaryDirectory(prefix=".singularity-pull-", dir=pull_dir) as scratch:
        work = Path(scratch)
        tmp = work / "tmp"
        tmp.mkdir()
        env = os.environ.copy()
        for prefix in ("SINGULARITY", "APPTAINER"):
            env[f"{prefix}_CACHEDIR"] = str(work / "cache")
            env[f"{prefix}_TMPDIR"] = str(tmp)
            env.pop(f"{prefix}_PULLDIR", None)
            env.pop(f"{prefix}_PULLFOLDER", None)
        for name, image in images.items():
            target = pull_dir / name
            if image_exists(cache_dir / name) or image_exists(target):
                continue
            print(f"Pulling {image}", flush=True)
            try:
                subprocess.run(
                    ["singularity", "pull", "--disable-cache", name, f"docker://{image}"],
                    cwd=work, env=env, check=True,
                )
            except subprocess.CalledProcessError:
                print(f"Pull failed for {image}", file=sys.stderr)
                failures += 1
                continue
            downloaded = work / name
            if not image_exists(downloaded):
                print(f"Pull produced no image for {image}", file=sys.stderr)
                failures += 1
                continue
            downloaded.replace(target)
    return 1 if failures else 0


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache-dir", type=Path,
                        default=Path(os.environ.get("NXF_SINGULARITY_CACHEDIR") or "/fs2/jakob/containers"),
                        help="Existing Nextflow image cache. Defaults to %(default)s.")
    parser.add_argument("--pull-dir", type=Path, help="Writable staging directory for missing images.")
    args = parser.parse_args()
    cache_dir = args.cache_dir.expanduser().resolve()
    pull_dir = args.pull_dir.expanduser().resolve() if args.pull_dir else None
    if cache_dir.exists() and not cache_dir.is_dir():
        parser.error(f"Cache path must be a directory: {cache_dir}")
    if pull_dir and (pull_dir == cache_dir or cache_dir in pull_dir.parents):
        parser.error("Choose a staging directory outside the cache.")

    try:
        images = module_images()
        names = {cache_name(image): image for image in images}
        if len(names) != len(images):
            raise ValueError("Two container images resolve to the same cache filename.")

        pending = {}
        print(f"Checking {cache_dir}")
        if not cache_dir.exists():
            print("Cache directory is absent.")
        for name, image in names.items():
            display_name = name
            if image_exists(cache_dir / name):
                status = "cached"
            elif pull_dir and image_exists(pull_dir / name):
                status = "staged"
            else:
                status = "missing"
                pending[name] = image
                display_name = f"{name} (docker://{image})"
            print(f"{status:7} {display_name}")
        print(f"{len(pending)} of {len(names)} images still need pulling.", flush=True)
        if pending and pull_dir:
            return stage_images(pending, cache_dir, pull_dir)
        return 1 if pending else 0
    except (OSError, ValueError) as error:
        print(error, file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
