"""Train a serializable BPE model on separate sequence records."""

import bz2
import gzip
from itertools import islice
from pathlib import Path

from Bio import SeqIO
from tokenizers import Tokenizer, models, normalizers, trainers

from .tables import output

FORMATS = {".fa": "fasta", ".fna": "fasta", ".fasta": "fasta", ".fastq": "fastq", ".fq": "fastq"}
OPENERS = {".gz": gzip.open, ".bz2": bz2.open}


def file_format(path):
    name = Path(path)
    if name.suffix.lower() in OPENERS:
        name = name.with_suffix("")
    return FORMATS.get(name.suffix.lower())


class DNABPETokenizer:
    def __init__(self, vocab_size=10000, unk_token="[UNK]", batch_size=1000):
        if vocab_size < 6 or batch_size < 1:
            raise ValueError("Use a vocabulary of at least 6 and a positive batch size")
        self.files = []
        self.batch_size = batch_size
        self.tokenizer = Tokenizer(models.BPE(unk_token=unk_token))
        self.tokenizer.normalizer = normalizers.Lowercase()
        self.trainer = trainers.BpeTrainer(
            vocab_size=vocab_size,
            special_tokens=[unk_token],
            initial_alphabet=list("acgtn"),
            show_progress=False,
        )

    def add_file(self, file_path):
        path = Path(file_path)
        if not path.is_file() or not file_format(path):
            raise ValueError(f"Expected a FASTA or FASTQ file: {path}")
        self.files.append(path)

    def add_files_from_directory(self, directory):
        for path in sorted(Path(directory).iterdir()):
            if path.is_file() and file_format(path):
                self.add_file(path)

    def open_file(self, filename):
        return OPENERS.get(Path(filename).suffix.lower(), open)(filename, "rt", encoding="ascii")

    def get_sequences_from_file(self, filename):
        with self.open_file(filename) as stream:
            found = False
            for record in SeqIO.parse(stream, file_format(filename)):
                if not record.seq:
                    raise ValueError(f"Empty sequence in {filename}")
                found = True
                yield str(record.seq)
            if not found:
                raise ValueError(f"No records in {filename}")

    def batch_iterator(self):
        if not self.files:
            raise ValueError("No training files")
        for path in self.files:
            records = self.get_sequences_from_file(path)
            while chunk := list(islice(records, self.batch_size)):
                yield chunk

    def parallel_batch_iterator(self):
        # The tokenizer handles parallelism inside each batch.
        yield from self.batch_iterator()

    def train(self, use_parallel=True):
        batches = self.parallel_batch_iterator() if use_parallel else self.batch_iterator()
        self.tokenizer.train_from_iterator(batches, trainer=self.trainer)

    def save(self, output_path):
        with output(output_path) as f:
            f.write(self.tokenizer.to_str())
