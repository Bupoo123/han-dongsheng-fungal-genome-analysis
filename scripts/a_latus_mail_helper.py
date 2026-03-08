#!/usr/bin/env python3
from __future__ import annotations

import argparse
import email
import imaplib
import json
import os
import smtplib
import ssl
from email.message import EmailMessage
from pathlib import Path


CONFIG_PATH = Path.home() / ".codex" / "mail_runtime" / "a_latus_mail.json"


def load_config() -> dict:
    if not CONFIG_PATH.exists():
        raise SystemExit(f"Missing config: {CONFIG_PATH}")
    return json.loads(CONFIG_PATH.read_text())


def connect_imap(cfg: dict) -> imaplib.IMAP4_SSL:
    conn = imaplib.IMAP4_SSL(cfg["imap_server"], int(cfg["imap_port"]))
    conn.login(cfg["email"], cfg["imap_password"])
    return conn


def latest_unread(subject_contains: str | None = None) -> int:
    cfg = load_config()
    with connect_imap(cfg) as conn:
        # 163 IMAP may reject mailbox selection as "Unsafe Login" unless the client sends an ID handshake first.
        conn.xatom("ID", '("name" "Codex Mail Helper" "version" "1.0" "vendor" "OpenAI" "contact" "bupoo@163.com")')
        status, _ = conn.select("INBOX")
        if status != "OK":
            status, _ = conn.select()
        if status != "OK":
            raise SystemExit("IMAP select failed")
        status, data = conn.search(None, "UNSEEN")
        if status != "OK":
            raise SystemExit("IMAP search failed")
        ids = data[0].split()
        ids = list(reversed(ids))
        for msg_id in ids:
            status, payload = conn.fetch(msg_id, "(RFC822)")
            if status != "OK":
                continue
            msg = email.message_from_bytes(payload[0][1])
            subject = str(email.header.make_header(email.header.decode_header(msg.get("Subject", ""))))
            if subject_contains and subject_contains not in subject:
                continue
            body = ""
            if msg.is_multipart():
                for part in msg.walk():
                    if part.get_content_type() == "text/plain" and "attachment" not in str(part.get("Content-Disposition", "")):
                        body = part.get_payload(decode=True).decode(part.get_content_charset() or "utf-8", errors="replace")
                        break
            else:
                body = msg.get_payload(decode=True).decode(msg.get_content_charset() or "utf-8", errors="replace")
            print(json.dumps({
                "id": msg_id.decode(),
                "subject": subject,
                "from": msg.get("From", ""),
                "date": msg.get("Date", ""),
                "body": body.strip(),
            }, ensure_ascii=False, indent=2))
            return 0
    print("{}")
    return 0


def send_mail(to: str, subject: str, body: str, attachments: list[str]) -> int:
    cfg = load_config()
    msg = EmailMessage()
    msg["From"] = cfg["email"]
    msg["To"] = to
    msg["Subject"] = subject
    msg.set_content(body)
    for path_str in attachments:
        path = Path(path_str)
        data = path.read_bytes()
        subtype = "zip" if path.suffix.lower() == ".zip" else "octet-stream"
        msg.add_attachment(data, maintype="application", subtype=subtype, filename=path.name)
    ctx = ssl.create_default_context()
    with smtplib.SMTP_SSL(cfg["smtp_server"], int(cfg["smtp_port"]), context=ctx, timeout=30) as smtp:
        smtp.login(cfg["email"], cfg["smtp_password"])
        smtp.send_message(msg)
    print(json.dumps({"sent": True, "to": to, "subject": subject}, ensure_ascii=False))
    return 0


def mark_seen(message_id: str) -> int:
    cfg = load_config()
    with connect_imap(cfg) as conn:
        conn.xatom("ID", '("name" "Codex Mail Helper" "version" "1.0" "vendor" "OpenAI" "contact" "bupoo@163.com")')
        status, _ = conn.select("INBOX")
        if status != "OK":
            raise SystemExit("IMAP select failed")
        status, _ = conn.store(message_id, "+FLAGS", "\\Seen")
        if status != "OK":
            raise SystemExit(f"Failed to mark seen: {message_id}")
    print(json.dumps({"marked_seen": message_id}, ensure_ascii=False))
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Mail helper for A.latus project")
    sub = parser.add_subparsers(dest="cmd", required=True)

    check = sub.add_parser("check-latest-unread")
    check.add_argument("--subject-contains", default=None)

    send = sub.add_parser("send")
    send.add_argument("--to", required=True)
    send.add_argument("--subject", required=True)
    send.add_argument("--body", required=True)
    send.add_argument("--attach", action="append", default=[])

    mark = sub.add_parser("mark-seen")
    mark.add_argument("--id", required=True)

    args = parser.parse_args()
    if args.cmd == "check-latest-unread":
        return latest_unread(args.subject_contains)
    if args.cmd == "mark-seen":
        return mark_seen(args.id)
    return send_mail(args.to, args.subject, args.body, args.attach)


if __name__ == "__main__":
    raise SystemExit(main())
