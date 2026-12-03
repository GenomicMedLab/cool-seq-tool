"""Define the shared Cool-Seq-Tool exception hierarchy.

Module-specific exceptions can extend these classes in the modules that raise them.
"""


class CoolSeqToolError(Exception):
    """Base class for Cool-Seq-Tool exceptions."""


class MappingError(CoolSeqToolError):
    """Cool-Seq-Tool could not map the requested coordinates."""


class SeqRepoAccessError(CoolSeqToolError):
    """SeqRepo could not resolve the requested sequence or identifier."""


class SequenceNotFoundError(SeqRepoAccessError, KeyError):
    """SeqRepo has no sequence data for the requested accession."""

    def __str__(self) -> str:
        """Describe the missing sequence.

        :returns: Message identifying the accession stored as the missing key.
        """
        return f"No sequence data for {self.args[0]} in SeqRepo"

    def __init__(self, accession: str) -> None:
        """Record the missing sequence key.

        :param accession: Requested sequence accession.
        """
        super().__init__(accession)
