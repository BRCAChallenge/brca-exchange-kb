#!/usr/bin/env python
"""Dump a release's PostgreSQL schema into a directory:

    <output-dir>/schema.sql       pg_dump --schema-only of the whole schema
    <output-dir>/<table>.tsv      one tab-separated file (with header) per table

Tables are discovered from information_schema rather than hard-coded, so new
tables are picked up automatically. Each table is dumped ordered by its
primary key (when it has one) so dumps are diffable across releases.
"""
import os
import subprocess

import click
import psycopg2
from psycopg2 import sql


def _list_tables(cur, schema):
    cur.execute(
        """SELECT table_name FROM information_schema.tables
           WHERE table_schema = %s AND table_type = 'BASE TABLE'
           ORDER BY table_name""",
        (schema,))
    return [r[0] for r in cur.fetchall()]


def _primary_key_columns(cur, schema, table):
    cur.execute(
        """SELECT a.attname
           FROM pg_index i
           JOIN pg_attribute a ON a.attrelid = i.indrelid AND a.attnum = ANY(i.indkey)
           WHERE i.indrelid = %s::regclass AND i.indisprimary
           ORDER BY array_position(i.indkey, a.attnum)""",
        (f'"{schema}"."{table}"',))
    return [r[0] for r in cur.fetchall()]


@click.command()
@click.option('--db-url', default='postgresql://postgres:postgres@localhost/storage.pg',
              envvar='PIPELINE_DB_URL', show_default=True)
@click.option('--schema', default='pipeline', show_default=True)
@click.option('--output-dir', required=True, type=click.Path(file_okay=False),
              help='Directory to write schema.sql and per-table .tsv dumps into')
def main(db_url, schema, output_dir):
    os.makedirs(output_dir, exist_ok=True)

    subprocess.run(
        ['pg_dump', '--dbname', db_url, '--schema-only', '--no-owner', '--no-privileges',
         '--schema', schema, '--file', os.path.join(output_dir, 'schema.sql')],
        check=True)

    conn = psycopg2.connect(db_url)
    try:
        # One read-only snapshot for all tables, so the dumps are mutually consistent.
        conn.set_session(isolation_level='REPEATABLE READ', readonly=True)
        with conn.cursor() as cur:
            for table in _list_tables(cur, schema):
                pk = _primary_key_columns(cur, schema, table)
                query = sql.SQL('SELECT * FROM {}.{}').format(
                    sql.Identifier(schema), sql.Identifier(table))
                if pk:
                    query += sql.SQL(' ORDER BY {}').format(
                        sql.SQL(', ').join(map(sql.Identifier, pk)))
                copy = sql.SQL(
                    "COPY ({}) TO STDOUT WITH (FORMAT csv, DELIMITER E'\\t', HEADER)"
                ).format(query)
                with open(os.path.join(output_dir, f'{table}.tsv'), 'w') as f:
                    cur.copy_expert(copy.as_string(conn), f)
                click.echo(f'dumped {schema}.{table}')
    finally:
        conn.close()


if __name__ == '__main__':
    main()
