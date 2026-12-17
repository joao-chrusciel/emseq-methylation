"""Unit tests that keep containers/versions.txt and src/nextflow.config in step."""

import os
import re
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..")
IMAGES = {
    "TRIM_GALORE": "trimgalore",
    "BWAMETH": "bwameth",
    "TOOLS": "tools",
    "PARABRICKS": "parabricks",
    "PICARD": "picard",
    "SAMTOOLS": "samtools",
    "METHYLDACKEL": "methyldackel",
}


def read_versions():
    with open(os.path.join(ROOT, "containers", "versions.txt")) as fh:
        return dict(line.rstrip("\n").split("=", 1) for line in fh if "=" in line)


def read_config_images():
    with open(os.path.join(ROOT, "src", "nextflow.config")) as fh:
        text = fh.read()
    return dict(re.findall(r"^\s*container_(\w+) = '([^']*)'", text, flags=re.M))


class ContainerPinsTest(unittest.TestCase):
    def test_every_image_is_pinned_by_digest(self):
        for name, image in read_config_images().items():
            self.assertRegex(image, r"^[a-z0-9./-]+@sha256:[0-9a-f]{64}$", name)

    def test_config_matches_versions_file(self):
        versions = read_versions()
        config = read_config_images()
        self.assertEqual(set(config), set(IMAGES.values()))
        for key, param in IMAGES.items():
            repository = versions[key + "_IMAGE"].rsplit(":", 1)[0]
            self.assertEqual(config[param], "%s@%s" % (repository, versions[key + "_DIGEST"]), param)

    def test_tag_carries_the_version(self):
        versions = read_versions()
        for key in IMAGES:
            if key == "TOOLS":
                continue
            tag = versions[key + "_IMAGE"].rsplit(":", 1)[1]
            self.assertTrue(tag.startswith(versions[key + "_VERSION"]), key)


if __name__ == "__main__":
    unittest.main()
