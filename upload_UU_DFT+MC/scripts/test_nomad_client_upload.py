"""Minimal test script for uploading a single zip to NOMAD using nomad.client.api."""

import argparse
import os
from pathlib import Path


def load_token(token_file: Path) -> str:
    """Read the NOMAD access token from env or an external token file.

    Args:
        token_file: Path to the file containing the Personal Access Token.

    Returns:
        The stripped access token string.
    """
    env_token = os.environ.get('NOMAD_CLIENT_ACCESS_TOKEN', '').strip()
    if env_token:
        return env_token
    return token_file.read_text(encoding='utf-8').strip()


def upload_zip(
    zip_path: Path,
    project_id: str,
    nomad_url: str,
    token_file: Path,
) -> tuple[int, str]:
    """Upload a single zip archive to NOMAD via nomad.client.api.put.

    Args:
        zip_path: Path to the local zip file to upload.
        project_id: Target NOMAD upload/project ID.
        nomad_url: Base NOMAD API URL (without trailing /v1).
        token_file: Path to the external PAT file if env var is unset.

    Returns:
        Tuple of (HTTP status code, first 300 characters of response text).
    """
    os.environ['NOMAD_CLIENT_URL'] = nomad_url.rstrip('/')
    os.environ['NOMAD_CLIENT_ACCESS_TOKEN'] = load_token(token_file)

    from nomad.client import api

    with zip_path.open('rb') as fh:
        response = api.put(
            f'uploads/{project_id}/raw/',
            files=[('file', (zip_path.name, fh, 'application/zip'))],
            auth=api.Auth(),
        )
    return response.status_code, response.text[:300]


def main() -> None:
    """Parse CLI arguments and run the single-zip NOMAD upload test."""
    parser = argparse.ArgumentParser(
        description='Minimal single-zip upload test using nomad.client.api.'
    )
    parser.add_argument(
        '--zip-path',
        type=Path,
        default=Path('uppsala-data/uploads/Al2Fe6C_archive.zip'),
        help='Path to the zip file to upload.',
    )
    parser.add_argument(
        '--project-id',
        default='5GZQjwUORbWYBQrgKbXz1A',
        help='Target NOMAD upload/project ID.',
    )
    parser.add_argument(
        '--nomad-url',
        # backend ingress has no ~1 MB body cap (public /prod edge 413s);
        # see local_docs/upload_size_limit_413.md round 3
        default='https://nomad-lab.eu/backend/api',
        help='NOMAD API base URL (before /v1).',
    )
    parser.add_argument(
        '--token-file',
        type=Path,
        default=Path.home() / '.config' / 'to-nomad' / 'token',
        help='Path to token file outside the repository.',
    )
    args = parser.parse_args()

    status_code, snippet = upload_zip(
        zip_path=args.zip_path,
        project_id=args.project_id,
        nomad_url=args.nomad_url,
        token_file=args.token_file,
    )
    print(f'HTTP {status_code}: {snippet}')


if __name__ == '__main__':
    main()
