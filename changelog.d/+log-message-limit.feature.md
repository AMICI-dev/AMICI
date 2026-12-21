Repeated simulation log messages (`ReturnData.messages`) are now limited.
For example, a NaN in the right-hand side that the solver repeatedly runs into
no longer produces thousands of identical warnings. Per message identifier and
subject (e.g., `xdot[0]` for `AMICI:NaN`), the first 10 messages are kept,
and further ones are replaced by a single message at the position of the 11th
that counts them and shows the last one. To bound memory usage, at most 1000
warnings and 1000 debug messages are kept, plus one message per severity that
counts any further ones. Errors are never suppressed
([#2558](https://github.com/AMICI-dev/AMICI/issues/2558)).
