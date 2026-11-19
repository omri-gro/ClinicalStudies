import warnings
import traceback
from contextlib import contextmanager

@contextmanager
def track_unique_issues(seen_issues: set, context_label: str = ""):
    """
    Context manager that catches exceptions and warnings, logging each unique
    signature only once based on the provided seen_issues set.
    """
    with warnings.catch_warnings(record=True) as caught_warnings:
        warnings.simplefilter("always")
        try:
            yield
        except Exception as e:
            error_signature = f"{type(e).__name__}: {str(e)}"
            if error_signature not in seen_issues:
                print(f"\n--- NEW ERROR ENCOUNTERED: {context_label} ---")
                traceback.print_exc()
                seen_issues.add(error_signature)
            else:
                print(f"Skipping {context_label}: {e}")
        finally:
            for w in caught_warnings:
                warning_signature = f"{w.category.__name__}: {str(w.message)}"
                if warning_signature not in seen_issues:
                    print(f"\n--- NEW WARNING ENCOUNTERED: {context_label} ---")
                    print(f"File: {w.filename}, Line: {w.lineno}")
                    print(warning_signature)
                    seen_issues.add(warning_signature)

# will use instead of track_unique_issues when not worried about console warnings spamming or want shorter prints
@contextmanager
def skip_on_error(context_label: str = "", verbose: bool = False):
    """
    Swallows exceptions to allow loops to continue.
    Can optionally print the skipped context if debugging is needed.
    """
    try:
        yield
    except Exception as e:
        if verbose:
            print_yellow(f"[Skipped] {context_label} | Reason: {e}")

# still need to implement these to init and old scripts
def print_red(msg: str):
    """Prints in red. Useful for errors."""
    print(f"\033[91m{msg}\033[0m")

def print_yellow(msg: str):
    """Prints in yellow. Useful for warnings"""
    print(f"\033[93m{msg}\033[0m")

def print_green(msg: str):
    """Prints in green. Useful for success"""
    print(f"\033[92m{msg}\033[0m")

def pass_red(msg: str) -> str:
    """Returns a red string, useful for passing directly into Exceptions."""
    return f"\033[91m{msg}\033[0m"

