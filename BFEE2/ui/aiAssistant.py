import html
import re
from queue import Empty, SimpleQueue
from threading import Thread

import requests
from PySide6 import QtCore
from PySide6.QtGui import QColor, QPalette, QTextCursor
from PySide6.QtWidgets import (
    QApplication, QHBoxLayout, QLabel, QLineEdit, QPushButton,
    QTextBrowser, QVBoxLayout, QWidget,
)

from BFEE2.skills import AISkillExecutor
from BFEE2.templates_readme import rags


def _request_completion(url, headers, data, replies, post):
    """Worker: use only plain request data, never a Qt object."""
    try:
        response = post(url, headers=headers, json=data, timeout=30)
        if response.status_code != 200:
            replies.put((False, f"API request failed: {response.status_code}"))
        else:
            content = response.json()["choices"][0]["message"]["content"]
            if not isinstance(content, str):
                raise ValueError("Expected text in API response")
            replies.put((True, content))
    except Exception as exc:
        replies.put((False, str(exc)))


class AIAssistantDialog(QWidget):
    """AI Assistant dialog for interactive help with OpenAI-compatible API"""

    THEME_COLORS = {
        "dark": {
            "surface": "#1e1e1e",
            "panel": "#2b2b2b",
            "border": "#555555",
            "text": "#f0f0f0",
            "accent": "#409EFF",
        },
        "light": {
            "surface": "#ffffff",
            "panel": "#f5f5f7",
            "border": "#d2d2d7",
            "text": "#1d1d1f",
            "accent": "#0071e3",
        },
        "ocean": {
            "surface": "#1e293b",
            "panel": "#0f172a",
            "border": "#334155",
            "text": "#f1f5f9",
            "accent": "#22d3ee",
        },
        "forest": {
            "surface": "#21252b",
            "panel": "#282c34",
            "border": "#3e4451",
            "text": "#abb2bf",
            "accent": "#98c379",
        },
        "candy": {
            "surface": "#2c2c2c",
            "panel": "#212121",
            "border": "#424242",
            "text": "#ffffff",
            "accent": "#ff007a",
        },
    }

    def __init__(self, parent=None, *, post=None):
        super().__init__(parent)
        self.parent = parent
        self._post = post if post is not None else requests.post
        self.skillExecutor = AISkillExecutor(self)
        self._replies = None
        self._replyTimer = QtCore.QTimer(self)
        self._replyTimer.timeout.connect(self._receiveReply)
        self._hasShownWelcomeMessage = False
        self._themeName = self._resolveThemeName()
        self._conversationEntries = []
        self._initUI()
        self._initSignalsSlots()
        self.setWindowTitle("AI Assistant")
        self.setGeometry(100, 100, 800, 600)
        self.setWindowFlags(self.windowFlags() | QtCore.Qt.Dialog | QtCore.Qt.Tool)
        self.messageHistory = ""

    def showEvent(self, event):
        """Display a welcome message the first time the dialog is opened."""
        super().showEvent(event)
        if not self._hasShownWelcomeMessage:
            self._appendConversationText(
                "AI: I am the BFEE3 AI assistant. I can explain the algorithms in BFEE3 and where they are best applied, help you configure options for generating input files, and describe what each option does."
            )
            self._hasShownWelcomeMessage = True

    def _initUI(self):
        """Initialize the UI for AI Assistant dialog"""

        self.mainLayout = QVBoxLayout()

        # Conversation display area
        self.conversationDisplay = QTextBrowser()
        self.conversationDisplay.setOpenExternalLinks(True)
        self.conversationDisplay.document().setDocumentMargin(8)
        self.applyTheme(self._themeName)

        # Input area
        self.inputLayout = QHBoxLayout()
        self.inputLineEdit = QLineEdit()
        self.inputLineEdit.setPlaceholderText("Type your message here...")
        self.sendButton = QPushButton("Send")

        self.inputLayout.addWidget(self.inputLineEdit)
        self.inputLayout.addWidget(self.sendButton)

        # Clear conversation button
        self.clearButton = QPushButton("Clear Conversation")

        # Layout assembly
        self.mainLayout.addWidget(
            QLabel("AI Assistant - Ask about and automate BFEE settings:")
        )
        self.mainLayout.addWidget(self.conversationDisplay)
        self.mainLayout.addLayout(self.inputLayout)
        self.mainLayout.addWidget(self.clearButton)

        self.setLayout(self.mainLayout)

    def _initSignalsSlots(self):
        """Initialize signals and slots"""
        self.sendButton.clicked.connect(self._sendMessage)
        self.inputLineEdit.returnPressed.connect(self._sendMessage)
        self.clearButton.clicked.connect(self._clearMessageHistory)

    def _sendMessage(self):
        """Send message to OpenAI-compatible API and display response"""

        user_message = self.inputLineEdit.text().strip()
        if not user_message or self._replies is not None:
            return

        # Add user message to display
        self._appendConversationText(f"You: {user_message}")
        self.messageHistory += f"You: {user_message}\n"
        self.inputLineEdit.clear()

        # Get API settings from parent's mainSettings
        if self.parent:
            api_base_url = (
                self.parent.mainSettings.openAICompatibleAPIAddressLineEdit.text()
                .strip()
            )
            api_key = (
                self.parent.mainSettings.openAICompatibleKeyLineEdit.text().strip()
            )
            model = (
                self.parent.mainSettings.openAICompatibleModelLineEdit.text().strip()
            )
            reasoning_effort = (
                self.parent.mainSettings.openAICompatibleReasoningEffortComboBox
                .currentText()
            )
            # optional parameters
            temperature_text = (
                self.parent.mainSettings.openAICompatibleTemperatureLineEdit.text()
                .strip()
            )
            top_p_text = (
                self.parent.mainSettings.openAICompatibleTopPLineEdit.text().strip()
            )
        else:
            self._appendConversationText("AI: Error - Cannot access API settings")
            self.messageHistory += f"AI: Error - Cannot access API settings\n"
            return

        if not api_base_url or not api_key or not model:
            settings_message = (
                "AI: Please configure OpenAI-compatible API address, key, "
                "and model in Settings first"
            )
            self._appendConversationText(settings_message)
            self.messageHistory += f"{settings_message}\n"
            return

        if not api_base_url.lower().startswith(("http://", "https://")):
            self._appendConversationText(
                "AI: Please configure a valid OpenAI-compatible API address in Settings"
            )
            self.messageHistory += (
                f"AI: Please configure a valid OpenAI-compatible API address in Settings\n"
            )
            return

        # Prepare API request
        try:
            headers = {
                "Authorization": f"Bearer {api_key}",
                "Content-Type": "application/json",
            }

            data = {
                "model": model,
                "messages": [
                    {"role": "system", "content": rags.systemPrompt},
                    {"role": "user", "content": self.messageHistory},
                ],
                "reasoning_effort": reasoning_effort,
            }
            if temperature_text:
                try:
                    data["temperature"] = float(temperature_text)
                except ValueError:
                    pass
            if top_p_text:
                try:
                    data["top_p"] = float(top_p_text)
                except ValueError:
                    pass

            # Each request owns its queue. Clearing or closing detaches the queue
            # without waiting for a network timeout or touching Qt from the worker.
            self._replies = SimpleQueue()
            self.sendButton.setEnabled(False)
            self.sendButton.setText("Receiving server response...")
            url = f"{api_base_url.rstrip('/')}/chat/completions"
            Thread(target=_request_completion, args=(url, headers, data, self._replies, self._post),
                   daemon=True).start()
            self._replyTimer.start(50)
        except Exception as e:
            self._discardReply()
            self._appendExecMessage(f"AI: Error - {e}")

    def _receiveReply(self):
        replies = self._replies
        # A modal generation prompt runs a nested event loop. Leave the reply
        # queued until the current operation has finished reading its settings.
        if replies is None or QApplication.activeModalWidget() is not None:
            return
        try:
            success, text = replies.get_nowait()
        except Empty:
            return
        self._replyTimer.stop()
        try:
            if success:
                self._appendExecMessage(f"AI: {text}")
                self.skillExecutor.execute(text)
            else:
                self._appendExecMessage(f"AI: Error - {text}")
        except Exception as exc:
            self._appendExecMessage(f"AI: Error - {exc}")
        finally:
            if replies is self._replies:
                self._discardReply()

    def _discardReply(self):
        self._replyTimer.stop()
        self._replies = None
        self.sendButton.setEnabled(True)
        self.sendButton.setText("Send")

    def closeEvent(self, event):
        self._discardReply()
        super().closeEvent(event)

    def _appendConversationText(self, text: str):
        """Append a chat message using a bubble-style layout."""
        self._conversationEntries.append(text)
        self._insertConversationText(text)

    def _insertConversationText(self, text: str):
        """Render one message entry in the conversation area."""
        message_type, speaker, content = self._classifyConversationText(text)
        bubble_html = self._buildConversationBubble(
            message_type, speaker, self._formatConversationBody(content)
        )

        cursor = self.conversationDisplay.textCursor()
        cursor.movePosition(QTextCursor.End)
        cursor.insertHtml(bubble_html)
        cursor.insertBlock()
        self.conversationDisplay.setTextCursor(cursor)

        scrollbar = self.conversationDisplay.verticalScrollBar()
        scrollbar.setValue(scrollbar.maximum())

    def _resolveThemeName(self):
        """Return the currently selected app theme."""
        if self.parent and hasattr(self.parent, "mainSettings"):
            return self.parent.mainSettings.currentTheme
        return "system"

    def applyTheme(self, theme_name=None):
        """Apply the current app theme to the conversation display."""
        self._themeName = theme_name or self._resolveThemeName()
        colors = self._getConversationThemeColors()
        self.conversationDisplay.setStyleSheet(
            f"""
            QTextBrowser {{
                background-color: {self._colorToCss(colors["surface"])};
                color: {self._colorToCss(colors["text"])};
                border: 1px solid {self._colorToCss(colors["border"])};
                border-radius: 10px;
                padding: 6px;
            }}
            QTextBrowser a {{
                color: {self._colorToCss(colors["accent"])};
            }}
            """
        )
        self._rerenderConversation()

    def _rerenderConversation(self):
        """Rebuild all bubbles so existing messages follow the current theme."""
        if not hasattr(self, "conversationDisplay"):
            return
        scrollbar = self.conversationDisplay.verticalScrollBar()
        keep_at_bottom = scrollbar.value() >= max(0, scrollbar.maximum() - 4)
        self.conversationDisplay.clear()
        for text in self._conversationEntries:
            self._insertConversationText(text)
        if keep_at_bottom:
            scrollbar.setValue(scrollbar.maximum())

    def _getConversationThemeColors(self):
        """Get the base colors for the chat UI."""
        theme_colors = self.THEME_COLORS.get(self._themeName)
        if theme_colors:
            return {name: QColor(value) for name, value in theme_colors.items()}

        palette = self.conversationDisplay.palette()
        return {
            "surface": palette.color(QPalette.Base),
            "panel": palette.color(QPalette.Window),
            "border": palette.color(QPalette.Mid),
            "text": palette.color(QPalette.Text),
            "accent": palette.color(QPalette.Highlight),
        }

    def _buildBubbleStyles(self):
        """Derive bubble colors from the active theme."""
        colors = self._getConversationThemeColors()

        user_background = self._blendColors(colors["panel"], colors["accent"], 0.82)
        user_text = self._idealForeground(user_background)
        ai_background = self._blendColors(colors["surface"], colors["panel"], 0.45)
        exec_background = self._blendColors(colors["surface"], colors["accent"], 0.14)

        return {
            "user": {
                "align": "right",
                "width": "78%",
                "background": self._colorToCss(user_background),
                "border": self._colorToCss(
                    self._blendColors(colors["border"], colors["accent"], 0.72)
                ),
                "text": self._colorToCss(user_text),
                "label": self._colorToCss(
                    self._blendColors(user_text, user_background, 0.28)
                ),
            },
            "ai": {
                "align": "left",
                "width": "78%",
                "background": self._colorToCss(ai_background),
                "border": self._colorToCss(
                    self._blendColors(colors["border"], colors["surface"], 0.22)
                ),
                "text": self._colorToCss(colors["text"]),
                "label": self._colorToCss(
                    self._blendColors(colors["text"], ai_background, 0.34)
                ),
            },
            "exec": {
                "align": "center",
                "width": "62%",
                "background": self._colorToCss(exec_background),
                "border": self._colorToCss(
                    self._blendColors(colors["border"], colors["accent"], 0.26)
                ),
                "text": self._colorToCss(colors["text"]),
                "label": self._colorToCss(
                    self._blendColors(colors["text"], exec_background, 0.34)
                ),
            },
        }

    def _blendColors(self, base: QColor, overlay: QColor, alpha: float):
        """Blend two colors and return a new QColor."""
        alpha = max(0.0, min(alpha, 1.0))
        return QColor(
            round(base.red() * (1.0 - alpha) + overlay.red() * alpha),
            round(base.green() * (1.0 - alpha) + overlay.green() * alpha),
            round(base.blue() * (1.0 - alpha) + overlay.blue() * alpha),
        )

    def _idealForeground(self, background: QColor):
        """Pick a readable foreground color for a given background."""
        luminance = (
            0.299 * background.red()
            + 0.587 * background.green()
            + 0.114 * background.blue()
        )
        return QColor("#111111") if luminance > 170 else QColor("#ffffff")

    def _colorToCss(self, color: QColor):
        """Convert QColor to a CSS hex string."""
        return color.name()

    def _classifyConversationText(self, text: str):
        """Map plain text messages into display roles for chat bubbles."""
        if text.startswith("You: "):
            return ("user", "You", text[5:])
        if text.startswith("AI: "):
            return ("ai", "AI Assistant", text[4:])
        return ("exec", "BFEE2", text)

    def _formatConversationBody(self, text: str):
        """Escape user content and turn plain URLs into clickable links."""
        escaped_text = html.escape(text)
        escaped_text = re.sub(
            r"(https?://[^\s<]+)",
            r'<a href="\1" style="color: inherit; text-decoration: underline;">\1</a>',
            escaped_text,
        )
        return escaped_text.replace("\n", "<br>")

    def _buildConversationBubble(self, message_type: str, speaker: str, body_html: str):
        """Render one message bubble aligned by speaker."""
        bubble_styles = self._buildBubbleStyles()
        style = bubble_styles[message_type]

        return f"""
<table width="100%" cellspacing="0" cellpadding="0" style="margin: 0 0 12px 0;">
  <tr>
    <td align="{style["align"]}">
      <table width="{style["width"]}" cellspacing="0" cellpadding="0"
             style="background-color: {style["background"]};
                    border: 1px solid {style["border"]};
                    border-radius: 14px;">
        <tr>
          <td style="padding: 10px 12px;">
            <div style="font-size: 10pt; font-weight: 600; color: {style["label"]}; margin-bottom: 4px;">
              {html.escape(speaker)}
            </div>
            <div style="font-size: 10pt; line-height: 1.45; color: {style["text"]}; white-space: pre-wrap;">
              {body_html}
            </div>
          </td>
        </tr>
      </table>
    </td>
  </tr>
</table>
"""

    def _clearMessageHistory(self):
        """Clear the message history"""
        self._discardReply()
        self.conversationDisplay.clear()
        self._conversationEntries = []
        self.messageHistory = ""

    def _appendExecMessage(self, message: str):
        """Append execution status message to the AI dialog."""
        self._appendConversationText(message)
        self.messageHistory += message + "\n"

    def _execute_skill_json(self, ai_text: str):
        """Parse and execute whitelisted skills from a JSON payload."""
        self.skillExecutor.execute(ai_text)

    def _execute_suggested_calls(self, ai_text: str):
        """
        Backward-compatible wrapper. The old dynamic function-call execution path
        has been replaced by JSON skill dispatch with a strict whitelist.
        """
        self._execute_skill_json(ai_text)
