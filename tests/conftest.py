# Copyright 2026 Contributors
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Pytest configuration ensuring scripts directory is in sys.path."""

import pathlib
import sys

root = pathlib.Path(__file__).resolve().parent.parent
scripts_dir = root / "scripts"
skill_scripts_dir = root / "skills" / "gtex_databasee_visualize" / "scripts"

for d in [scripts_dir, skill_scripts_dir, root]:
    d_str = str(d)
    if d_str not in sys.path:
        sys.path.insert(0, d_str)
