#!/usr/bin/env python3
"""Anonymous read-only FTP server for the parity matrix's ftp:// sources.
Usage: ftp_server.py PORT [DIR]   (needs pyftpdlib)"""
import logging
import sys
from pyftpdlib.authorizers import DummyAuthorizer
from pyftpdlib.handlers import FTPHandler
from pyftpdlib.servers import FTPServer

logging.disable(logging.CRITICAL)
a = DummyAuthorizer()
a.add_anonymous(sys.argv[2] if len(sys.argv) > 2 else ".")
FTPHandler.authorizer = a
FTPServer(("127.0.0.1", int(sys.argv[1])), FTPHandler).serve_forever()
